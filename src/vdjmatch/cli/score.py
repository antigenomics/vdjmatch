"""Score receptor sequences against peptide–MHC targets in a reference catalogue."""
from functools import wraps
from pathlib import Path

from . import cpu_budget
from .rule_options import add_rule_options
from ..config import (BACKGROUND_SEED, DEFAULT_NEIGHBORHOOD, MAX_BACKGROUND_PROBES, MIN_BACKGROUND_PROBES,
                      MIN_TAIL_SAMPLES, NEIGHBORHOOD_ARMS, NEIGHBORHOOD_CENTRING, TARGET_PRIORS)
from ..reference import VDJDB_SPECIES, mark_valid_junctions as _all_valid
# Replay scripts also import these calculations by their historical CLI names.
from ..runner.scoring import (  # noqa: F401
    CHAINS, REGION_WEIGHTS, _reference_keys, _declared_targets, _reference_catalogue, _catalogue,
    _regional_corrections, _experimental_distances, _junction_codes, _coded, _prior_penalties,
    _endpoint_penalties, _distance_blocks, _source_exact_masks, _search_target_indices,
    _background_probes, _background_distances, _finish_scores, _panel_channel, _panel_bits,
    resolve_scoring_rule, _neighborhood_blocks as _score_neighborhood, _collect_neighborhood,
    _paired_neighborhood_catalogues, _paired_neighborhood_components,
    _combine_paired_neighborhood, _paired_neighborhood_blocks, _winning_scores, _call_table,
    _target_axis, _score_sources, _score_binding,
)


JUNCTION_COLUMNS = {"a": "junction_aa_alpha", "b": "junction_aa_beta"}
V_CALL_COLUMNS = {"a": "v_call_alpha", "b": "v_call_beta"}


@wraps(_score_neighborhood)
def _neighborhood_blocks(*args, **kwargs):
    # Historical replay scripts intercept the distance blocks through this module.
    return _score_neighborhood(*args, distance_blocks=_distance_blocks, **kwargs)


def register(subparsers):
    parser = subparsers.add_parser(
        "score", help=__doc__,
        description="Score each query against the requested targets in a fixed reference. "
                    "Native distances combine junction alignment and germline contacts. "
                    "The inverse-rank score combines target proximity and enrichment "
                    "against other-peptide reference keys.",
        epilog="Read base.npz (array base) with rows in queries.tsv and columns in targets.tsv. "
               "maxima.tsv reports the strongest targets and ties. manifest.json records the rule "
               "and reference. --maxima-only omits the matrix.")
    parser.add_argument("queries", type=Path, help="AIRR query table")
    parser.add_argument("--species", choices=("mouse", "human"), default="human")
    parser.add_argument("--locus", choices=tuple(CHAINS), default="paired")
    parser.add_argument("--reference-population", choices=("curated-benchmark", "all-valid"),
                        default="curated-benchmark")
    parser.add_argument("--vdjdb", "--reference", type=Path, required=True, dest="vdjdb",
                        help="Local VDJdb release ZIP, or a labeled reference table under "
                             "--reference-format labels")
    parser.add_argument("--reference-format", choices=("vdjdb", "labels"), default="vdjdb",
                        help="labels reads a plain table of junctions, V/J calls and a label "
                             "or epitope column, so a fixed mini-database of a few targets is "
                             "searched by the same scorer as the whole catalogue")
    exact_policy = parser.add_mutually_exclusive_group()
    exact_policy.add_argument("--exclude-exact", action="store_true",
                              help="Benchmark only: exclude matching full junctions from the hit lists")
    exact_policy.add_argument("--exclude-source-exact", metavar="REFERENCE_ID",
                              help="Single-chain neighborhood benchmark: mask exact hits supported only by this source")
    parser.add_argument("--null-source", help="Declare all input queries as one named calibration null")
    parser.add_argument("--maxima-only", action="store_true",
                        help="Export complete-query winner scores and ties without the per-target matrix")
    parser.add_argument("--neighborhood", choices=NEIGHBORHOOD_ARMS, default=DEFAULT_NEIGHBORHOOD,
                        help=f"Arm of the neighbourhood score (default: {DEFAULT_NEIGHBORHOOD}). "
                             "This is the scoring route; the arms other than the default and "
                             "order-statistic are ablation comparators, not alternatives to choose "
                             "between.")
    parser.add_argument("--junction-prior", type=Path,
                        help="Override the bundled AIRR Control counts with a directory containing transitions.tsv, codon-origin-counts.tsv and position-origin-context.tsv for pair-relative junction substitution costs")
    parser.add_argument("--neighborhood-distance", choices=("native", "hamming", "levenshtein", "edit-bridge", "affine-cdr3"),
                        help="Distance for the experimental neighborhood replay (default: native)")
    parser.add_argument("--neighborhood-cost-table", type=Path,
                        help="Explicit integer substitution-cost TSV for native neighborhood geometry")
    parser.add_argument("--search-targets", type=Path,
                        help="Restrict winning labels to exact pMHC tuples in a TSV")
    add_rule_options(parser)
    parser.add_argument("--reference-balanced", action="store_true",
                        help="Apply source weights and median centering to the human inverse-rank replay")
    parser.add_argument("--neighborhood-centring", choices=NEIGHBORHOOD_CENTRING, default="none",
                        help="Place the similarity term on a common scale across targets of "
                             "unequal reference count. 'order-statistic' subtracts the proximity "
                             "a target of that size yields under the lane's own background "
                             "distribution, 'standardised' also divides by the spread that "
                             "order statistic has, and 'tail-probability' replaces the term with "
                             "the surprisal of the order statistic itself; 'none' is the frozen "
                             "scorer.")
    parser.add_argument("--target-prior", choices=TARGET_PRIORS, default="none",
                        help="State the prevalence of each declared target explicitly. "
                             "'catalogue-share' adds log2 of the target's share of the "
                             "declared reference records, the ordinary Bayes prior to the "
                             "likelihood ratios the evidence terms already supply.")
    parser.add_argument("--panel-evidence", action="store_true",
                        help="Add one-versus-many reference evidence against the rest of the "
                             "declared panel: CDR3 position residues and V identity, each a "
                             "Jeffreys-smoothed log-odds in bits summed at unit weight, using "
                             "fixed reference profiles for all queries")
    parser.add_argument("--paired-marginals", action="store_true",
                        help="Add one-third same-target marginal support to the paired neighborhood score")
    parser.add_argument("--threads", type=cpu_budget, default="0")
    parser.add_argument("--output-dir", type=Path, required=True, help="Fresh directory for paired motif rank inputs")
    parser.set_defaults(func=main)


def main(args):
    import json

    import numpy as np
    import polars as pl
    from .equal_tail import _queries
    from .. import db
    from ..db.cache import sha256
    from ..evalue.equal_tail import _prepare

    out = args.output_dir
    if out.exists() or out.is_symlink():
        raise ValueError("score requires a fresh output directory")
    reference_format = getattr(args, "reference_format", "vdjdb")
    if not args.vdjdb.is_file() or (reference_format == "vdjdb" and args.vdjdb.suffix != ".zip"):
        raise ValueError("score requires a local VDJdb release ZIP, or --reference-format labels")
    species = getattr(args, "species", "mouse")
    locus = getattr(args, "locus", "paired")
    chains = CHAINS[locus]
    reference_population = getattr(args, "reference_population", "curated-benchmark")
    maxima_only = getattr(args, "maxima_only", False)
    tie_policy = getattr(args, "tie_policy", "abstain")
    # One scoring route. ``--neighborhood`` selects which arm of it runs, never whether
    # a search is scored at all.
    neighborhood = getattr(args, "neighborhood", None) or DEFAULT_NEIGHBORHOOD
    distance_rule = getattr(args, "neighborhood_distance", None)
    cost_table = getattr(args, "neighborhood_cost_table", None)
    search_targets = getattr(args, "search_targets", None)
    if distance_rule and not neighborhood:
        raise ValueError("--neighborhood-distance requires a neighborhood replay")
    if cost_table is not None and (not neighborhood or distance_rule not in (None, "native")):
        raise ValueError("--neighborhood-cost-table requires native neighborhood geometry")
    reference_balanced = getattr(args, "reference_balanced", False)
    if reference_balanced and (species != "human" or neighborhood != "inverse-rank" or
                               distance_rule not in (None, "native") or cost_table is None):
        raise ValueError("--reference-balanced requires human inverse-rank with an explicit native cost table")
    paired_marginals = getattr(args, "paired_marginals", False) or (reference_balanced and locus == "paired")
    if paired_marginals and (not neighborhood or locus != "paired"):
        raise ValueError("--paired-marginals requires a paired neighborhood replay")
    source_exact = getattr(args, "exclude_source_exact", None)
    if source_exact is not None and (not neighborhood or locus == "paired" or args.exclude_exact
                                     or not source_exact.strip()):
        raise ValueError("--exclude-source-exact requires a single-chain neighborhood replay and one reference ID")
    if tie_policy != "abstain":
        raise ValueError("--neighborhood requires ordinary abstaining winner selection without runner-up export")
    null_source = args.null_source.strip() if args.null_source is not None else None
    if null_source == "":
        raise ValueError("--null-source must name a nonempty null population")
    inputs = {"reference": args.vdjdb, "queries": args.queries}
    if search_targets is not None:
        if not search_targets.is_file():
            raise ValueError("--search-targets requires a local TSV file")
        inputs["search_targets"] = search_targets
    if cost_table is not None:
        if not cost_table.is_file():
            raise ValueError("--neighborhood-cost-table requires a local TSV file")
        inputs["neighborhood_cost_table"] = cost_table
        if null_source is None:
            null_source = "withheld"
    digests = {name: sha256(path) for name, path in inputs.items()}
    # The verb resolves the deployed rule whoever built the namespace. The parser fills
    # these in for a command line; an internal caller that hands over a bare namespace --
    # `mouse-paired-rank` is the one in the package -- used to fall through to the
    # geometry's own argument defaults instead, which left its distances in native cost
    # units and so in a different scale from the enrichment they were added to.
    context, distance_options, _, table = resolve_scoring_rule(
        species=species, locus=locus, chains=chains,
        regions=getattr(args, "score_regions", None),
        matrix=getattr(args, "score_matrix", None),
        weighting=getattr(args, "score_position_weighting", None),
        mhc_class=getattr(args, "score_mhc_class", None),
        interface_weight=getattr(args, "score_interface_weight", 0.0),
        junction_prior=getattr(args, "junction_prior", None),
        cost_table=cost_table, neighborhood=neighborhood, distance_rule=distance_rule)
    if distance_rule == "affine-cdr3":
        from ..match.alignment import native_affine_cdr3_options

        distance_options["affine_options"] = native_affine_cdr3_options(2 * context["distance_units"][0])
    organism = VDJDB_SPECIES[species]
    if reference_format == "labels":
        # The same reader ``match --reference-format labels`` uses, so a mini-database of a
        # few targets is curated, normalised and searched exactly as the release catalogue
        # is. Curation is off because a user-owned table has no VDJdb curation to apply.
        from ..db.schema import normalize
        from ..db.vdjdb import _select_reference
        from ..evalue.control import _organism
        from ..io.airr import _read_table

        table = _read_table(args.vdjdb)
        if "species" not in table.columns:
            raise ValueError("a labeled reference needs a species column")
        # "human" and "HomoSapiens" name the same population; the release catalogue spells
        # it the second way, so a user-owned table is mapped onto that spelling rather than
        # silently selecting nothing.
        catalogue_spelling = VDJDB_SPECIES
        spelling = {value: catalogue_spelling.get(_organism(value))
                    for value in table["species"].drop_nulls().unique()}
        table = table.with_columns(
            pl.col("species").replace_strict(spelling, default=None))
        raw = _select_reference(normalize(table, source_curation=False), species=organism)
    else:
        raw = db.load(args.vdjdb, species=organism)
    if reference_population == "all-valid":
        raw = _all_valid(raw)
    if paired_marginals:
        catalogues = _paired_neighborhood_catalogues(raw, context["model"], species)
        fixed, targets, groups, backgrounds, _, shared = catalogues["paired"]
    elif reference_balanced:
        reference_rows, reference_keys = _reference_keys(raw, context["model"], locus)
        fixed, targets, groups, backgrounds, _, shared = _catalogue(
            reference_rows, reference_keys, species=species, locus=locus, source_counts=False)
    else:
        fixed, targets, groups, backgrounds, _, shared = _reference_catalogue(
            raw, context["model"], species=species, locus=locus,
            background_memberships=False, source_counts=False)
    queries, ingestion = _queries(args.queries, locus, species, declared=False)
    if queries.is_empty() or queries.height * len(chains) != ingestion["output_rows"] or not queries.select(pl.all_horizontal(
        pl.col("cdr3" + chain).str.contains(r"^[ACDEFGHIKLMNPQRSTVWY]+$").fill_null(False) for chain in chains
    ).all()).item():
        raise ValueError(f"provide complete {species} {locus} queries with canonical junctions")
    queries = _prepare(queries, chains, context["model"])
    base = None
    target_indices = None if search_targets is None else _search_target_indices(search_targets, targets)
    target_axis = _target_axis(targets if target_indices is None else targets[target_indices])
    labels = target_axis["target"].to_list()
    if target_indices is not None and not neighborhood:
        groups = [groups[i] for i in target_indices]
        backgrounds = [backgrounds[i] for i in target_indices]
        if shared is not None:
            pool_keys, pool_of, dropped = shared
            shared = (pool_keys, [pool_of[i] for i in target_indices],
                      [dropped[i] for i in target_indices])
        target_indices = None
    from ..evalue.neighborhood import paths_taken, reset_paths_taken

    # The 1.3.2/1.3.3 fast paths are gated on properties of the run, so the
    # receipt must say which route this search actually took.
    reset_paths_taken()
    source_masks = None
    if paired_marginals:
        blocks = _paired_neighborhood_blocks(queries, catalogues, context, arm=neighborhood,
                                             threads=args.threads, exclude_exact=args.exclude_exact,
                                             distance_options=distance_options, target_indices=target_indices,
                                             reference_balanced=reference_balanced)
        base, maxima = _collect_neighborhood(queries, blocks, labels, null_source, maxima_only=maxima_only)
    else:
        source_masks = None if source_exact is None else _source_exact_masks(
            raw, context["model"], fixed, targets, groups, backgrounds, species=species, locus=locus,
            source=source_exact,
        )
        pool_weights = None
        if reference_balanced:
            from ..evalue.reference_balance import median_offset, reference_pool_weights

            def pool_weights(_fixed, axis, groups, controls, indices, _locus):
                return list(reference_pool_weights(reference_rows, axis if indices is None else axis[indices],
                                                   groups, controls))

        blocks = _neighborhood_blocks(
            queries, fixed, targets, groups, backgrounds, context, arm=neighborhood,
            threads=args.threads, exclude_exact=args.exclude_exact, locus=locus,
            columns=max(fixed.height, len(groups)), source_masks=source_masks,
            distance_options=distance_options, target_indices=target_indices, pool_weights=pool_weights,
            parallel_reduction=reference_balanced,
            centring=getattr(args, "neighborhood_centring", "none"),
            panel_evidence=getattr(args, "panel_evidence", False),
            target_prior=getattr(args, "target_prior", "none"), shared=shared,
        )
        if reference_balanced:
            blocks = ((rows, scores, median_offset(scores)) for rows, scores in blocks)
        base, maxima = _collect_neighborhood(queries, blocks, labels, null_source, maxima_only=maxima_only)
    if digests != {name: sha256(path) for name, path in inputs.items()}:
        raise ValueError("score inputs changed during replay")
    out.mkdir(parents=True, exist_ok=False)
    if base is not None:
        np.savez(out / "base.npz", base=base)
    junctions = [pl.col("cdr3" + c).alias(JUNCTION_COLUMNS[c]) for c in chains]
    # The queries' resolved V alleles travel with their junctions for the same reason the
    # references' do: a matched rival comparison is run from these files and nothing else.
    query_genes = [pl.col("native" + c).alias(V_CALL_COLUMNS[c]) for c in chains]
    queries.select("query_id", *junctions, *query_genes).write_csv(
        out / "queries.tsv", separator="\t")
    target_axis.write_csv(out / "targets.tsv", separator="\t")
    exported_groups = groups if target_indices is None else [groups[i] for i in target_indices]
    # The resolved V alleles travel with the junctions. A matched rival comparison needs
    # the same reference population this search used, gene calls included, and this file
    # is the only place it is written down.
    genes = [pl.col("native" + c).alias(V_CALL_COLUMNS[c]) for c in chains]
    member_rows = pl.DataFrame({
        "reference_key": np.concatenate(exported_groups),
        "target": np.repeat(labels, [len(group) for group in exported_groups]),
    }).join(fixed.select("reference_key", *junctions, *genes), on="reference_key",
            validate="m:1", maintain_order="left")
    if source_masks is not None:
        indices = range(len(groups)) if target_indices is None else target_indices
        maskable = np.concatenate([np.isin(groups[i], source_masks[i][0]) for i in indices])
        member_rows = member_rows.with_columns(pl.Series("source_exact_maskable", maskable))
    member_rows.write_csv(out / "memberships.tsv", separator="\t")
    if neighborhood == "inverse-rank" and not reference_balanced and not paired_marginals:
        from ..evalue import relative_support
        maxima = maxima.with_columns(
            pl.Series("relative_support", relative_support(maxima["score"].to_numpy())).fill_nan(None))
    maxima.write_csv(out / "maxima.tsv", separator="\t")
    binding = _score_binding(fixed.height, args.exclude_exact, context=context, species=species, locus=locus,
                             distance_options=distance_options,
                             reference_population=reference_population, tie_policy=tie_policy,
                             neighborhood=neighborhood)
    if source_exact is not None:
        binding["competitive_rule"]["exact_only_source"] = source_exact
    if cost_table is not None:
        from ..match import scoring

        binding["competitive_rule"]["cost_table"] = {
            "sha256": digests["neighborhood_cost_table"],
            "native_maximum": context["distance_units"][0],
            "normalized_maximum": 4,
        }
        binding["score_sources_sha256"][scoring.__name__] = sha256(Path(scoring.__file__))
    if distance_rule and distance_rule != "native":
        from ..match import alignment

        binding["score_sources_sha256"][alignment.__name__] = sha256(Path(alignment.__file__))
        binding["competitive_rule"]["distance"] = distance_options
        if distance_rule in ("hamming", "levenshtein"):
            binding["competitive_rule"].pop("junction_trim")
    if reference_balanced:
        from ..evalue import reference_balance

        binding["competitive_rule"]["reference_balanced"] = {
            "key_weights": "unit" if locus == "paired" else "equal-source-mass-within-pool",
            "quarter_median_component": "weaker-marginal" if locus == "paired" else "combined",
        }
        binding["score_sources_sha256"][reference_balance.__name__] = sha256(Path(reference_balance.__file__))
    if paired_marginals:
        binding["competitive_rule"]["same_target_marginals"] = {
            "weight": 1 / 3,
            "fallback": "linked or both marginal lanes on the same pMHC",
            "reference_keys": {lane: catalogues[lane][0].height for lane in ("TRA", "TRB")},
        }
    if getattr(args, "neighborhood_centring", "none") != "none":
        # The similarity term's pool-size treatment changes the comparison between
        # targets, so it belongs in the rule a replay is bound to.
        binding["competitive_rule"]["neighborhood_centring"] = args.neighborhood_centring
        binding["competitive_rule"]["background_sample"] = {
            "unit": "reference receptor", "seed": BACKGROUND_SEED,
            "rule": "enough pairs that the smallest order-statistic quantile the rank "
                    f"budget reads rests on {MIN_TAIL_SAMPLES} observations",
            "bounds": [MIN_BACKGROUND_PROBES, MAX_BACKGROUND_PROBES],
        }
    if getattr(args, "target_prior", "none") != "none":
        binding["competitive_rule"]["target_prior"] = {
            "rule": args.target_prior, "unit": "bits",
            "definition": "log2(target reference records / all declared reference records)",
        }
    if getattr(args, "panel_evidence", False):
        from ..evalue import panel_evidence

        binding["competitive_rule"]["panel_evidence"] = {
            "channels": ["cdr3-position-residue", "v-identity"],
            "statistic": "one-versus-many log-odds against the rest of the declared panel",
            "unit": "bits", "prior": f"Dirichlet({panel_evidence.ALPHA}) per category",
            "span": panel_evidence.SPAN, "junction_trim": list(panel_evidence.TRIM),
            "withdrawal": "none", "vocabulary": "declared reference panel",
        }
        binding["score_sources_sha256"][panel_evidence.__name__] = sha256(Path(panel_evidence.__file__))
    if search_targets is not None:
        binding["competitive_rule"]["target_scope"] = "explicit-pmhc"
    (out / "manifest.json").write_text(json.dumps({
        "inputs_sha256": digests, **binding,
        "reduction_paths": paths_taken(),
        "queries": queries.height, "targets": target_axis.height,
        "supported_queries": maxima["maximum"].count(),
        "unique_winners": maxima.filter(~pl.col("tied"))["score"].count(),
        "callable_queries": maxima["score"].count(),
        "top_ties": int(maxima["tied"].sum()), "null_source": null_source,
        "motif_reference_keys": member_rows["reference_key"].n_unique(), "maxima_only": maxima_only,
        "threads": args.threads,
        "outputs_sha256": {file.name: sha256(file) for file in sorted(out.iterdir())},
    }, indent=2) + "\n")
    return 0
