"""Stream receptor distances under the declared scoring rule."""

from __future__ import annotations

from pathlib import Path

from . import cpu_budget
from .rule_options import GERMLINE_HELP, add_rule_options


def register(subparsers):
    parser = subparsers.add_parser(
        "dist", description=GERMLINE_HELP, help="receptor distances under the declared scoring rule")
    parser.add_argument("queries", type=Path, help="TSV of query receptors")
    parser.add_argument("--reference", type=Path, help="reference table (default: queries)")
    parser.add_argument("--species", choices=("human", "mouse"), default="human")
    parser.add_argument("--locus", choices=("TRA", "TRB", "paired"), default="TRB")
    parser.add_argument("--radius", type=float, default=None,
                        help="keep pairs at most this far apart, in deployed distance units "
                             "(one maximal substitution is 4); unset keeps every pair")
    parser.add_argument("--nearest", type=int, metavar="K",
                        help="keep the nearest K references per query, including all ties at K")
    parser.add_argument("--keep-unmatched", action="store_true",
                        help="retain queries without hits with empty reference and distance")
    parser.add_argument("--exclude-self", action="store_true",
                        help="skip the diagonal when --reference is omitted")
    parser.add_argument("--junction-col", default="junction_aa")
    parser.add_argument("--v-col", default="v_call")
    parser.add_argument("--alpha-junction-col", default="junction_aa_alpha")
    parser.add_argument("--alpha-v-col", default="v_call_alpha")
    parser.add_argument("--id-col", default=None,
                        help="query identity column; defaults to the row index")
    parser.add_argument("--reference-id-col", default=None,
                        help="reference identity column (default: --id-col for self, row index otherwise)")
    parser.add_argument("--threads", type=cpu_budget, default="0")
    parser.add_argument("--output", type=Path, required=True,
                        help="long TSV of query, reference and distance")
    add_rule_options(parser)
    parser.set_defaults(func=main)
    return parser


def main(args):
    from ..distances import _pair_blocks
    from ..io.airr import read_table

    if args.output.exists() or args.output.is_symlink():
        raise FileExistsError("dist requires a fresh output path")
    queries = read_table(args.queries)
    reference = read_table(args.reference) if args.reference is not None else None
    n_ref = queries.height if reference is None else reference.height
    if not args.keep_unmatched and (queries.is_empty() or not n_ref):
        raise ValueError("dist needs a nonempty query and reference table")
    options = {k: v for k, v in vars(args).items() if k not in {"cmd", "func", "output", "queries", "reference"}}
    args.output.parent.mkdir(parents=True, exist_ok=True)
    count = 0
    unmatched = 0
    stream = args.output.open("xb")
    try:
        with stream:
            for i, block in enumerate(_pair_blocks(queries, reference, **options)):
                block.write_csv(stream, separator="\t", include_header=i == 0)
                count += block.height
                unmatched += block["reference"].null_count()
    except BaseException:
        args.output.unlink(missing_ok=True)
        raise
    detail = f" ({unmatched:,} unmatched)" if unmatched else ""
    print(f"{count - unmatched:,} pairs from {queries.height:,} queries{detail} "
          f"against {n_ref:,} references -> {args.output}")
    return 0
