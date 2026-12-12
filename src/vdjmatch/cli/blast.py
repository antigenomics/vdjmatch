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
from ..runner.calibration import _source, _calibrate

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
