r"""Estimate expected neighbour counts from a finite control repertoire.

The BLAST claim is that the number of database neighbours a query has can be predicted
from a background: with :math:`N` target keys and :math:`M` control keys, a query with
:math:`n_{\text{control}}` neighbours in the control is expected to have

.. math:: E = \frac{N}{M}\, n_{\text{control}}

neighbours in the target by the background process alone. Anything above that is the
antigen-driven convergence the annotation is reading. The claim is therefore testable
without any labels: score the predicted :math:`E` against the observed target count on
the same queries, and report their agreement.

This verb does exactly that and nothing else. The computation is
``seqtree.evalue.evalues`` through :func:`vdjmatch.evalue.single.query_evalues`, which
is one batched native scan per population -- never one per query -- and the search budget
comes from :func:`vdjmatch.match.scope.graded_search_params`, which owns that
construction. Building ``SearchParams`` by hand leaves the per-operation edit limits at
zero and silently returns no hits at any penalty.

It is deliberately separate from ``vdjmatch blast``. ``blast`` calibrates the *complete*
open-set decision -- target selection, acceptance cutoff and abstention -- against a
background replayed through the whole scorer, and needs two score directories to do it.
This reports the per-query tail that the formalism predicts, from three sequence columns.
"""
from pathlib import Path

from . import cpu_budget


def register(subparsers):
    parser = subparsers.add_parser("evalue", help=__doc__.splitlines()[0])
    parser.add_argument("queries", type=Path, help="query table")
    parser.add_argument("--target", type=Path, required=True,
                        help="the population an E-value is expected against, usually a "
                             "VDJdb catalogue exported by `vdjmatch cohort`")
    parser.add_argument("--control", type=Path, required=True,
                        help="the declared background, e.g. a pinned ISALGO AIRR Control "
                             "lane. Its identity and sampling unit are the caller's to "
                             "record; this verb reports the key count it actually used")
    parser.add_argument("--junction-col", default="junction_aa",
                        help="junction column, in all three tables unless overridden")
    parser.add_argument("--target-junction-col", default=None)
    parser.add_argument("--control-junction-col", default=None)
    parser.add_argument("--radius", type=int, default=2,
                        help="search radius in edits; the budget is built by "
                             "`match.scope.graded_search_params`")
    parser.add_argument("--exclude-exact", action="store_true",
                        help="puncture distance-0 hits on both sides. This is a hit-list "
                             "filter only: no key is removed from either population, so "
                             "N and M are unchanged")
    parser.add_argument("--threads", type=cpu_budget, default="0")
    parser.add_argument("--output", type=Path, required=True)
    parser.set_defaults(func=main)
    return parser


def _junctions(path, column, fallback, *, unique):
    """Junctions from one column.

    ``unique`` separates the two roles a junction column plays here. A *reference*
    population enters the ratio :math:`N/M` as a count of distinct search keys, so its
    duplicates are collapsed -- the same junction observed twice is one key. A *query*
    list is the caller's own rows, and :func:`~vdjmatch.evalue.single.query_evalues`
    returns one row per input in input order; collapsing them would silently return a
    different table from the one asked for.
    """
    import polars as pl

    table = pl.read_csv(path, separator="\t", infer_schema_length=None)
    from ..io.columns import junction_column
    name = junction_column(table, column or fallback)
    if name not in table.columns:
        raise ValueError(f"{name} absent from {path}; it has {', '.join(table.columns)}")
    values = table[name].cast(pl.String).str.strip_chars().str.to_uppercase()
    if not unique and (values.null_count() or (values == "").any()):
        raise ValueError(f"{path} has missing query junctions in {name}")
    values = values.drop_nulls()
    return (values.unique(maintain_order=True) if unique else values).to_list()


def main(args):
    import polars as pl
    from seqtree import Index

    from ..evalue.single import query_evalues
    from ..match.scope import graded_search_params

    queries = _junctions(args.queries, args.junction_col, "junction_aa", unique=False)
    target_keys = _junctions(args.target, args.target_junction_col, args.junction_col, unique=True)
    control_keys = _junctions(args.control, args.control_junction_col, args.junction_col, unique=True)

    table = query_evalues(
        Index.build(target_keys), Index.build(control_keys), queries,
        graded_search_params(args.radius), threads=args.threads,
        exclude_exact=args.exclude_exact)

    # The calibration check: does the control-predicted E track the observed count?
    # Over **every** query, not only those with a hit. A query the background predicts
    # few neighbours for and which then has none is the prediction coming true at the
    # low end; dropping it would keep only the queries the formalism finds easiest and
    # report a number from a population the caller did not ask about. Both columns are
    # per query, so the agreement is recomputable from the table alone.
    supported = table.filter(pl.col("n_target") > 0)
    agreement = None
    if table.height >= 3:
        agreement = table.select(
            pl.corr("E", "n_target", method="spearman").alias("spearman"),
            pl.corr(pl.col("E").log1p(), pl.col("n_target").log1p()).alias("pearson_log1p"),
        ).row(0)

    args.output.parent.mkdir(parents=True, exist_ok=True)
    table.write_csv(args.output, separator="\t")
    print(f"evalue: {len(queries):,} queries, radius {args.radius}, "
          f"N={len(target_keys):,} target keys, M={len(control_keys):,} control keys")
    print(f"  {supported.height:,} of {len(queries):,} queries have a target hit; "
          f"median E {table['E'].median():.4g} over all queries, "
          f"max n_target {int(table['n_target'].max() or 0)}")
    if agreement:
        print(f"  predicted E against observed n_target: Spearman {agreement[0]:.4f}, "
              f"Pearson(log1p) {agreement[1]:.4f}")
    else:
        print("  fewer than three queries; no agreement reported")
    print(f"  -> {args.output}")
    return 0
