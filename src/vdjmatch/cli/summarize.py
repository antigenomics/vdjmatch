"""Count overlapping receptor neighborhoods once per sample and query group."""
from pathlib import Path


def register(subparsers):
    parser = subparsers.add_parser("summarize", help=__doc__)
    parser.add_argument("--edges", type=Path, required=True, help="long table from vdjmatch dist")
    parser.add_argument("--queries", type=Path, required=True, help="original query population")
    parser.add_argument("--reference", type=Path, required=True, help="complete reference population including misses")
    parser.add_argument("--id-col", help="same query identity as dist, default row index")
    parser.add_argument("--reference-id-col", help="same reference identity as dist, default row index")
    parser.add_argument("--group-col", help="query panel column, default one group for all queries")
    parser.add_argument("--sample-col", default="sample_id", help="reference sample column (default sample_id)")
    parser.add_argument("--count-col", help="nonnegative integer reference abundance, default one per row")
    parser.add_argument("--output", type=Path, required=True, help="fresh summary TSV")
    parser.set_defaults(func=main)


def main(args):
    from ..aggregate.neighborhoods import summarize_neighborhoods

    if args.output.exists():
        raise FileExistsError("summarize requires a fresh output path")
    table = summarize_neighborhoods(
        args.edges, args.queries, args.reference, id_col=args.id_col, reference_id_col=args.reference_id_col,
        group_col=args.group_col, sample_col=args.sample_col, count_col=args.count_col)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("xb") as stream:
        table.write_csv(stream, separator="\t")
    return 0
