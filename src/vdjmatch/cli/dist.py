"""Receptor-to-receptor distance under the declared scoring rule.

The lowest verb of the set: no targets, no evidence, no calls -- just the distance the
rest of the tool is built on, as a long table a script can join against. ``search`` is
sequence-only; this one carries the V genes, so it is the geometry the score actually
uses, under whichever rule the run declares.
"""

from __future__ import annotations

from pathlib import Path

from . import cpu_budget
from .rule_options import GERMLINE_HELP, add_rule_options

#: A block of this many query rows keeps one distance plane inside a few hundred MiB
#: whatever the reference size, which is what lets the command stream a large query set.
PLANE_CELLS = 4_000_000


def register(subparsers):
    parser = subparsers.add_parser(
        "dist", description=GERMLINE_HELP, help="receptor distances under the declared scoring rule")
    parser.add_argument("queries", type=Path, help="TSV of query receptors")
    parser.add_argument("--reference", type=Path, required=True,
                        help="TSV of reference receptors")
    parser.add_argument("--species", choices=("human", "mouse"), default="human")
    parser.add_argument("--locus", choices=("TRA", "TRB", "paired"), default="TRB")
    parser.add_argument("--radius", type=float, default=None,
                        help="keep pairs at most this far apart, in deployed distance units "
                             "(one maximal substitution is 4); unset keeps every pair")
    parser.add_argument("--junction-col", default="junction_aa")
    parser.add_argument("--v-col", default="v_call")
    parser.add_argument("--alpha-junction-col", default="junction_aa_alpha")
    parser.add_argument("--alpha-v-col", default="v_call_alpha")
    parser.add_argument("--id-col", default=None,
                        help="query identity column; defaults to the row index")
    parser.add_argument("--reference-id-col", default=None,
                        help="reference identity column; defaults to the row index")
    parser.add_argument("--threads", type=cpu_budget, default="0")
    parser.add_argument("--output", type=Path, required=True,
                        help="long TSV of query, reference and distance")
    add_rule_options(parser)
    parser.set_defaults(func=main)
    return parser


def _receptors(frame, args, chains, model):
    """Per-chain junction and V columns, in the order the paired geometry expects."""
    if len(chains) == 2:
        columns = ((args.alpha_junction_col, args.alpha_v_col), (args.junction_col, args.v_col))
    else:
        columns = ((args.junction_col, args.v_col),)
    aliases = {"v_call": ("v",)}
    if len(chains) == 2:
        aliases = {"v_call_alpha": ("v_alpha",), "v_call": ("v_call_beta", "v_beta"),
                   "junction_aa": ("junction_aa_beta", "cdr3_aa_beta", "cdr3_beta")}
    def column(name):
        return next((key for key in (name, *aliases.get(name, ())) if key in frame.columns), name)
    from ..io.columns import junction_column
    columns = [(junction_column(frame, column(j)), column(v)) for j, v in columns]
    missing = [c for j, v in columns for c in (j, v) if c not in frame.columns and (c == j or v not in {"v_call", "v_call_alpha"})]
    if missing:
        raise ValueError(f"{', '.join(sorted(set(missing)))} absent from the input")
    from ..match.v_loop_model import resolve_with_fallback
    import polars as pl

    seqs, genes = [], []
    for chain, (junction, v) in zip(chains, columns):
        seq = frame[junction].cast(pl.String).str.strip_chars().str.to_uppercase()
        calls = frame[v] if v in frame.columns else pl.repeat(None, frame.height, dtype=pl.String, eager=True)
        alleles, _, _ = resolve_with_fallback(calls, model, locus="TRA" if chain == "a" else "TRB",
                                           junctions=seq, species=args.species)
        seqs.append(seq.to_list())
        genes.append(alleles.to_list())
    return seqs, genes


def main(args):
    import numpy as np
    import polars as pl

    from ..match.geometry import distance_matrix, paired_distance_matrix
    from ..runner.scoring import _endpoint_penalties, resolve_scoring_rule
    from ..match.score_rule import (block_extras, deployed_scale, junction_shaping,
                                    loci_for, profiles_or_flat)

    if args.output.exists():
        raise FileExistsError("dist requires a fresh output path")
    chains = "ab" if args.locus == "paired" else ("a" if args.locus == "TRA" else "b")
    queries = pl.read_csv(args.queries, separator="\t", infer_schema_length=None)
    reference = pl.read_csv(args.reference, separator="\t", infer_schema_length=None)
    if queries.is_empty() or reference.is_empty():
        raise ValueError("dist needs a nonempty query and reference table")

    context, _, matrix, _ = resolve_scoring_rule(
        species=args.species, locus=args.locus, chains=chains, matrix=args.score_matrix,
        regions=args.score_regions, mhc_class=args.score_mhc_class,
        weighting=args.score_position_weighting)
    scale = deployed_scale(context)
    loci = loci_for(chains)
    shaped = junction_shaping(args.score_position_weighting, args.species, loci)

    query_seq, query_v = _receptors(queries, args, chains, context["model"])
    ref_seq, ref_v = _receptors(reference, args, chains, context["model"])
    reference_profiles = [profiles_or_flat(shaped[c], ref_seq[c], ref_v[c], loci[c], species=args.species)
                          for c in range(len(chains))]
    query_ids = (queries[args.id_col] if args.id_col else
                 pl.Series("query", np.arange(queries.height)))
    reference_ids = (reference[args.reference_id_col] if args.reference_id_col else
                     pl.Series("reference", np.arange(reference.height)))
    reference_ids = reference_ids.to_numpy()

    geometry = paired_distance_matrix if len(chains) == 2 else distance_matrix
    options = dict(species=args.species, threads=args.threads,
                   v_loop_distances=context, matrix=matrix, allow_short=True)
    if matrix == "vdjam":
        names = ("endpoint_costs",) if len(chains) == 1 else ("endpoint_costs_alpha", "endpoint_costs_beta")
        priors = [context["junction_priors"][lane] for lane in loci]
        ref_costs = [_endpoint_penalties(prior, seq) for prior, seq in zip(priors, ref_seq, strict=True)]
    step = max(1, PLANE_CELLS // reference.height)
    parts = []
    for start in range(0, queries.height, step):
        stop = min(start + step, queries.height)
        block_query = [chain[start:stop] for chain in query_seq]
        block_v = [chain[start:stop] for chain in query_v]
        extras = block_extras(
            shaped, chains, interface_weight=args.score_interface_weight,
            query=[profiles_or_flat(shaped[c], block_query[c], block_v[c], loci[c], species=args.species)
                   for c in range(len(chains))],
            reference=reference_profiles)
        if matrix == "vdjam":
            for i, name in enumerate(names):
                extras[name] = (_endpoint_penalties(priors[i], block_query[i]), ref_costs[i])
        plane = np.asarray(geometry(*block_query, *ref_seq, *block_v, *ref_v,
                                    **options, **extras), dtype=float)
        if matrix == "vdjam":
            # Use the same exactly representable divisor as the target scorer.
            plane /= context["distance_units"][0] / 4
        else:
            plane *= scale
        if args.radius is None:
            rows, cols = np.nonzero(np.isfinite(plane))
        else:
            rows, cols = np.nonzero(np.isfinite(plane) & (plane <= args.radius))
        if not len(rows):
            continue
        parts.append(pl.DataFrame({
            "query": query_ids[start:stop].to_numpy()[rows],
            "reference": reference_ids[cols],
            "distance": plane[rows, cols],
        }))
    pairs = (pl.concat(parts) if parts else
             pl.DataFrame(schema={"query": query_ids.dtype,
                                  "reference": pl.Int64, "distance": pl.Float64}))
    args.output.parent.mkdir(parents=True, exist_ok=True)
    pairs.write_csv(args.output, separator="\t")
    print(f"{pairs.height:,} pairs from {queries.height:,} queries "
          f"against {reference.height:,} references -> {args.output}")
    return 0
