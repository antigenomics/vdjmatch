"""Export a reference cohort from a release, as a flat joinable table.

The ordinary use is a floor: keep the peptides a release actually supports, by requiring
a minimum number of source records. Limiting a peptide **from above** is a different thing
entirely -- it balances a multi-class benchmark so a large class cannot dominate a metric --
and it is off unless `--balanced-cap` asks for it by name.
"""
from pathlib import Path

from .rule_options import add_rule_options  # noqa: F401  (kept for a uniform verb surface)

#: Organism spelling in the catalogue, by the species name the CLI takes.
ORGANISM = {"human": "HomoSapiens", "mouse": "MusMusculus"}
CHAINS = {"TRA": "a", "TRB": "b", "paired": "ab"}
#: Flat column names, one per chain letter.
JUNCTION = {"a": "junction_aa_alpha", "b": "junction_aa_beta"}
V_CALL = {"a": "v_call_alpha", "b": "v_call_beta"}


def register(subparsers):
    parser = subparsers.add_parser(
        "cohort", help="a reference cohort from a release, as a flat table")
    parser.add_argument("--vdjdb", "--reference", dest="vdjdb", type=Path, required=True)
    parser.add_argument("--species", choices=tuple(ORGANISM), default="human")
    parser.add_argument("--locus", choices=tuple(CHAINS), default="TRB")
    parser.add_argument("--reference-population",
                        choices=("curated-benchmark", "all-valid"),
                        default="curated-benchmark")
    parser.add_argument("--min-records", type=int, default=30,
                        help="the floor, and the ordinary option: source records a peptide "
                             "needs, counted before the receptor key is deduplicated, for "
                             "that peptide to be kept")
    parser.add_argument("--balanced-cap", dest="cap", type=int, default=0,
                        help="BENCHMARK BALANCING, off by default: keep at most this many "
                             "distinct receptors per peptide, in the table's own stable key "
                             "order, so one large class cannot dominate a multi-class "
                             "metric. This is not an annotation-time filter -- capping a "
                             "reference discards evidence a query would otherwise match")
    parser.add_argument("--mhc-class", choices=("MHCI", "MHCII"), default=None)
    parser.add_argument("--layout", choices=("flat", "airr"), default="flat",
                        help="'flat' is one row per receptor with chain-suffixed columns, "
                             "which joins against a clustering label table. 'airr' is the "
                             "long form the comparing verbs read: one row per chain, keyed "
                             "by pair_id, so the same file is both the query table and, "
                             "under --reference-format labels, the reference")
    parser.add_argument("--output", type=Path, required=True)
    parser.set_defaults(func=run)
    return parser


def run(args):
    import polars as pl

    from .. import db
    from .score import _all_valid, _reference_keys
    from ..match.geometry import load_v_loops

    chains = CHAINS[args.locus]
    raw = db.load(args.vdjdb, species=ORGANISM[args.species])
    if args.reference_population == "all-valid":
        raw = _all_valid(raw)
    # The V-loop table is the model the reference keys are resolved against; it is a
    # downloaded immutable input, not a computed one.
    model = load_v_loops(args.species)
    rows, _ = _reference_keys(raw, model, args.locus)
    # The single-chain path keeps the catalogue's dotted column names; the paired builder
    # renames them. One mapping, applied once, so the rest of this verb reads one spelling.
    spelling = {"antigen.epitope": "epitope", "mhc.a": "mhc_a",
                "mhc.b": "mhc_b", "mhc.class": "mhc_class"}
    rows = rows.rename({k: v for k, v in spelling.items()
                        if k in rows.columns and v not in rows.columns})
    if args.mhc_class is not None:
        rows = rows.filter(pl.col("mhc_class") == args.mhc_class)

    # Eligibility counts SOURCE RECORDS, before the receptor key is deduplicated: a
    # peptide carried by one clone observed many times is not thirty observations of the
    # peptide. Deduplication happens after the group has qualified, never before.
    records = rows.group_by("epitope").len("source_records")
    eligible = records.filter(pl.col("source_records") >= args.min_records)

    key = [field + chain for field in ("cdr3", "native") for chain in chains]
    cohort = (rows.join(eligible.select("epitope"), on="epitope", how="inner")
                  .unique(subset=["epitope", *key], maintain_order=True)
                  .sort("epitope", *key))
    if args.cap:
        # Balancing only. The stable key order above is the selection rule: deterministic,
        # reproducible, and independent of how the release happens to be ordered on disk.
        cohort = cohort.filter(pl.int_range(pl.len()).over("epitope") < args.cap)

    flat = cohort.select(
        "epitope", "mhc_a", "mhc_b", "mhc_class",
        pl.lit(args.species).alias("species"), pl.lit(args.locus).alias("locus"),
        *[pl.col("cdr3" + c).alias(JUNCTION[c]) for c in chains],
        *[pl.col("native" + c).alias(V_CALL[c]) for c in chains],
    ).with_row_index("receptor_id")
    args.output.parent.mkdir(parents=True, exist_ok=True)
    (flat if args.layout == "flat" else _airr(flat, chains)).write_csv(
        args.output, separator="\t")

    kept = records.join(eligible.select("epitope"), on="epitope", how="semi")
    print(f"{flat.height:,} receptors over {flat['epitope'].n_unique():,} peptides "
          f"({args.species} {args.locus}); {records.height - kept.height:,} peptides below "
          f"{args.min_records} source records dropped -> {args.output}")
    return 0


def _airr(flat, chains):
    """The long one-row-per-chain form ``score``, ``match`` and ``annotate`` read.

    The receptor id becomes ``pair_id``, so the two chains of a paired receptor stay
    linked, and ``epitope`` carries the label. Writing the query table and the labeled
    reference in one spelling is what lets a cohort be searched against itself.
    """
    import polars as pl

    locus = {"a": "TRA", "b": "TRB"}
    lanes = [
        flat.select(
            pl.col("receptor_id").cast(pl.String).alias("pair_id"),
            (pl.col("receptor_id").cast(pl.String) + "_" + locus[c]).alias("query_id"),
            pl.lit(locus[c]).alias("locus"), "species",
            pl.col(JUNCTION[c]).alias("junction_aa"), pl.col(V_CALL[c]).alias("v_call"),
            "epitope", "mhc_a", "mhc_b", "mhc_class",
        )
        for c in chains
    ]
    return pl.concat(lanes, how="vertical").sort("pair_id", "locus")
