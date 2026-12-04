r"""The winning target for each query, with its E-value and its abstention.

This is BLAST's question asked of a receptor: of every target in the database, which
one does this query align to best, and how often would a sequence that means nothing
score at least that well? The second half is the E-value, and it is reported the way
BLAST reports it -- as an expected count of chance hits, not as a probability -- except
that it is read off a matched null population rather than from Karlin--Altschul
asymptotics, because the composite evidence score is a sum of log-odds terms rather
than a single ungapped alignment. ``vdjmatch matrix-scale`` is where the analytic
:math:`\lambda` lives, for the junction term that does admit one.

Takes an ordinary ``vdjmatch score`` run and a matched null run of the same scorer,
reference and exact-hit policy. BLAST's option spellings (``--out``, ``--outfmt``) are
accepted for the ones that have a counterpart here.
"""
from pathlib import Path

#: BLAST's tabular ``-outfmt 6`` column order, restricted to the fields a receptor
#: search actually determines. A receptor hit has no percent identity or gap-open count
#: of its own -- the alignment is scored whole, over regions a plain sequence alignment
#: does not have -- so those BLAST columns are left out rather than invented.
OUTFMT6 = ("qseqid", "sseqid", "score", "evalue")


def register(subparsers):
    parser = subparsers.add_parser("blast", help="rank targets by evidence in bits and report an E-value")
    parser.add_argument("queries", type=Path, help="Ordinary score output directory")
    parser.add_argument("--null-dir", type=Path, required=True, help="Matching score output with --null-source")
    parser.add_argument("--target-fpr", type=float, required=True,
                        help="false-call rate the acceptance cutoff is set to; this is what "
                             "decides the abstention, and is separate from the E-value reported "
                             "beside each call")
    parser.add_argument("--confidence", type=float, required=True,
                        help="confidence the cutoff holds that rate on the null population")
    parser.add_argument("--outfmt", choices=("full", "6", "7"), default="full",
                        help="full keeps every call column; 6 is BLAST's headerless tabular "
                             f"({', '.join(OUTFMT6)}); 7 is 6 with the run recorded in # lines")
    parser.add_argument("--output-prefix", "--out", type=Path, required=True, dest="output_prefix")
    parser.set_defaults(func=main)


def _source(directory):
    from hashlib import sha256 as digest_bytes
    import json
    import polars as pl
    from .score import LITERAL_MIN_SCORE
    from ..db.cache import sha256

    manifest_path = directory / "manifest.json"
    maxima_path = directory / "maxima.tsv"
    targets_path = directory / "targets.tsv"
    source = manifest_path.read_bytes()
    manifest = json.loads(source)
    if not isinstance(manifest, dict) or not isinstance(manifest.get("inputs_sha256"), dict):
        raise ValueError("incomplete score manifest")
    if (manifest.get("species") not in ("mouse", "human") or "withholding_folds" in manifest
            or "withhold_peptides" in manifest.get("inputs_sha256", {})):
        raise ValueError("ordered VDJmatch calibration requires ordinary score populations")
    if not isinstance(manifest.get("score_geometry"), dict) or not manifest["score_geometry"]:
        raise ValueError("score manifest lacks the scoring geometry; regenerate the score directory before calibration")
    try:
        keys = ("score_geometry", "species", "exact_hits_excluded", "reference_keys", "region_weights", "competitive_rule",
                "software", "v_loop_model_sha256", "source_sha256")
        binding = {key: manifest[key] for key in keys}
        if "neighborhood" in binding["competitive_rule"]:
            binding["score_sources_sha256"] = manifest["score_sources_sha256"]
        binding["locus"] = manifest.get("locus", "paired")
        binding["reference_population"] = manifest.get("reference_population", "curated-benchmark")
        binding["tie_policy"] = manifest.get("tie_policy", "abstain")
        binding["literal_tie_min_score"] = manifest.get("literal_tie_min_score")
        if binding["tie_policy"] == "literal":
            if binding["locus"] != "paired" or binding["literal_tie_min_score"] != LITERAL_MIN_SCORE:
                raise ValueError("unknown literal tie gate for this VDJmatch locus")
        elif binding["tie_policy"] != "abstain" or binding["literal_tie_min_score"] is not None:
            raise ValueError("unknown VDJmatch tie policy")
        if binding["locus"] not in ("paired", "TRA", "TRB") or binding["reference_population"] not in (
                "curated-benchmark", "all-valid"):
            raise ValueError("unknown VDJmatch locus or reference population")
        binding["reference_sha256"] = manifest["inputs_sha256"]["reference"]
        query_input_sha256 = manifest["inputs_sha256"]["queries"]
        signed = {manifest_path: digest_bytes(source).hexdigest()}
        for path in (maxima_path, targets_path):
            signed[path] = sha256(path)
            if signed[path] != manifest["outputs_sha256"][path.name]:
                raise ValueError(f"{path.name} differs from its score manifest")
        binding["target_axis_sha256"] = manifest["outputs_sha256"][targets_path.name]
    except (KeyError, TypeError) as exc:
        raise ValueError("incomplete score manifest") from exc
    if not isinstance(binding["exact_hits_excluded"], bool):
        raise ValueError("score manifest must declare its exact-hit policy")
    columns = {"query_id": pl.String, "target": pl.String, "maximum": pl.Float64,
               "score": pl.Float64, "tied": pl.Boolean}
    if binding["tie_policy"] == "literal":
        columns.update(literal_target=pl.String, tie_resolved=pl.Boolean)
    frame = pl.read_csv(maxima_path, separator="\t", infer_schema_length=0, schema_overrides=columns)
    if set(columns) - set(frame.columns):
        raise ValueError("score maxima require the complete winner and tie columns")
    if frame.height != manifest.get("queries"):
        raise ValueError("maxima row count differs from its score manifest")
    score, maximum, tied = (frame[column] for column in ("score", "maximum", "tied"))
    supported = score.is_not_null()
    if binding["tie_policy"] == "literal":
        literal, resolved = frame["literal_target"], frame["tie_resolved"]
        eligible_tie = literal.is_not_null()
        expected = eligible_tie & maximum.ge(LITERAL_MIN_SCORE).fill_null(False)
        if ((eligible_tie & ~tied).any() or not resolved.equals(expected)
                or not frame["target"].filter(resolved).equals(literal.filter(resolved))):
            raise ValueError("maxima do not match the literal tie policy")
    else:
        resolved = pl.Series([False] * frame.height, dtype=pl.Boolean)
    if (tied.null_count() or not (tied & supported).equals(resolved)
            or not frame["target"].is_not_null().equals(supported)
            or not maximum.is_not_null().equals(tied | supported)
            or not maximum.drop_nulls().is_finite().all()
            or not score.filter(supported).equals(maximum.filter(supported))):
        raise ValueError("maxima must preserve unsupported queries and exact winner ties")
    return frame, binding, manifest.get("null_source"), query_input_sha256, signed


def _calibrate(queries, binding, nulls, null_binding, source, target_fpr, confidence):
    from .calibration import apply_calibration, null_tail_probabilities
    from .ordered_calls import fit_ordered_calls

    if binding != null_binding:
        differing = sorted(key for key in binding.keys() | null_binding.keys()
                           if binding.get(key) != null_binding.get(key))
        raise ValueError("query and null VDJmatch inputs must match in locus, reference, model, scorer, "
                         f"tie and exact-hit policy (differing fields: {', '.join(differing)})")
    if not source or "null_source" not in nulls.columns or set(nulls["null_source"]) != {source}:
        raise ValueError("null population must match its score --null-source declaration")
    recipe = fit_ordered_calls(nulls, target_fpr, confidence)
    accepted = apply_calibration(queries, recipe)
    calls, tails = null_tail_probabilities(accepted, nulls)
    import polars as pl

    # BLAST's E: the expected number of chance hits scoring at least this well. Here the
    # chance population is the declared null, so the inclusive tail count divided by the
    # number of null queries is that expectation directly, with no asymptotic form in
    # between. Ties and unsupported queries stay in the denominator.
    evalue = (tails["null_tail_count"].cast(pl.Float64)
              / tails["null_queries"].cast(pl.Float64)).alias("evalue")
    return calls.with_columns(tails["null_queries"], tails["null_tail_count"], evalue), recipe


def main(args):
    import json
    from ..db.cache import sha256
    from ..runner.annotation import _validate_output_paths

    queries, binding, _, query_input, query_paths = _source(args.queries)
    nulls, null_binding, source, null_input, null_paths = _source(args.null_dir)
    calls, recipe = _calibrate(queries, binding, nulls, null_binding, source, args.target_fpr, args.confidence)
    prefix = _validate_output_paths(args.output_prefix, [*query_paths, *null_paths],
                                    suffixes=(".calls.tsv", ".manifest.json"))
    if any(sha256(path) != expected for signed in (query_paths, null_paths) for path, expected in signed.items()):
        raise ValueError("VDJmatch score inputs changed during calibration")
    prefix.parent.mkdir(parents=True, exist_ok=True)
    calls_path = Path(str(prefix) + ".calls.tsv")
    _write_calls(calls, calls_path, getattr(args, "outfmt", "full"), recipe)
    Path(str(prefix) + ".manifest.json").write_text(json.dumps({
        "paired_binding": binding,
        "query_manifest_sha256": query_paths[args.queries / "manifest.json"],
        "null_manifest_sha256": null_paths[args.null_dir / "manifest.json"],
        "query_maxima_sha256": query_paths[args.queries / "maxima.tsv"],
        "null_maxima_sha256": null_paths[args.null_dir / "maxima.tsv"],
        "calibration_bank_replayed": query_input == null_input,
        "queries": calls.height,
        "accepted": int((calls["call_status"] == "accepted").sum()),
        "calibration": recipe, "calls_sha256": sha256(calls_path),
    }, indent=2, allow_nan=False) + "\n")
    return 0


def _write_calls(calls, path, outfmt, recipe):
    """BLAST tabular where asked for, the complete call table otherwise."""
    if outfmt == "full":
        calls.write_csv(path, separator="\t")
        return
    import polars as pl

    tabular = calls.select(
        pl.col("query_id").alias("qseqid"), pl.col("target").alias("sseqid"),
        pl.col("score"), pl.col("evalue"))
    body = tabular.write_csv(separator="\t", include_header=False)
    if outfmt == "6":
        path.write_text(body)
        return
    header = ["# vdjmatch blast", f"# Fields: {', '.join(OUTFMT6)}",
              f"# Cutoff: {recipe.get('cutoff')}", f"# Queries: {tabular.height}"]
    path.write_text("\n".join(header) + "\n" + body + "# BLAST processed "
                    f"{tabular.height} queries\n")
