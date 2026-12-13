"""Score declared target rectangles produced by a native comparator."""

import json
from pathlib import Path

from ..config import V_REGION_COPIES


#: Substitution tables an alternate-geometry arm may be run with. The rearrangement tables
#: are log-odds read off one locus's own recombination model, so they name their locus and a
#: paired rectangle has to be scored one chain at a time rather than with a single name.
TARGET_MATRICES = ("vdjam",
                   "rearrangement-human-TRA", "rearrangement-human-TRB",
                   "rearrangement-mouse-TRA", "rearrangement-mouse-TRB")


def register(subparsers):
    parser = subparsers.add_parser("score-targets", help=__doc__)
    parser.add_argument("rectangle", type=Path, help="Native distance matrix and aligned receptor identifiers, junctions and V genes in NPZ")
    parser.add_argument("--locus", required=True, choices=("TRA", "TRB", "paired"))
    parser.add_argument("--species", default="human", choices=("human", "mouse"))
    parser.add_argument("--exclude-exact", action="store_true",
                        help="Mask exact junction hits, requiring both junctions for paired cases")
    parser.add_argument("--contact-partner", choices=("peptide", "mhc", "opposite_chain"),
                        help="Weight each aligned V-loop column by how often its IMGT position "
                             "is measured in contact with this partner, in place of the "
                             "historical rectangle weights")
    parser.add_argument("--contact-statistic", default="prevalence", choices=("prevalence", "mass"),
                        help="Contact statistic: the fraction of structures showing a contact "
                             "at that position, or the total contact count there")
    parser.add_argument("--target-matrix", choices=TARGET_MATRICES,
                        help="Recompute the target side of the rectangle with this substitution "
                             "table and our own junction and V-loop geometry, in place of the "
                             "supplied comparator distances. The comparator score and query support "
                             "stay on the supplied rectangle. Candidate distances use the "
                             "four-unit maximal-substitution scale. Coordinates whose V call or "
                             "junction the model cannot resolve keep the supplied distance.")
    parser.add_argument("--target-position-weighting", default="uniform",
                        choices=("uniform", "ndn", "auto"),
                        help="Shape the recomputed junction term by the non-templated share "
                             "of each position times its informativeness, at mean one over "
                             "the trimmed core, so the junction weight keeps the meaning it "
                             "has under uniform weights. 'auto' applies that per chain, "
                             "where the locus recombines through a D segment and the "
                             "junction therefore carries two independent non-templated "
                             "inserts rather than one. Requires --target-matrix.")
    parser.add_argument("--target-v-regions", default="cdr12plus",
                        choices=tuple(V_REGION_COPIES),
                        help="Aligned germline regions the target side scores. "
                             "'cdr12-fmu' is the IMGT decomposition with no CDR2.5 "
                             "pseudo-loop: CDR1 and CDR2, plus F_mu, the MHC-contacting "
                             "framework region -- the framework positions the structural "
                             "atlas measures against MHC. 'cdr12plus-mhc' is the same "
                             "extension applied on top of the CDR2.5 base. Both add "
                             "positions rather than reweighting the ones already scored. "
                             "Requires --target-matrix.")
    parser.add_argument("--target-interface-weight", type=float, default=0.0,
                        help="Weight of the measured alpha-beta contact term, in the same "
                             "units as the aligned-loop term. The term is a property of the "
                             "two chains together, so it applies to a paired rectangle only "
                             "Zero, the default, omits it. Requires --target-matrix.")
    parser.add_argument("--output-prefix", type=Path, required=True)
    parser.set_defaults(func=main)


def main(args):
    import numpy as np
    import polars as pl

    from ..runner.scoring import CHAINS
    from ..io.columns import AA_PATTERN
    from ..match.score_rule import _regional_corrections
    from ..db.cache import sha256
    from ..evalue.fixed_target import fixed_target_scores, recomputed_target
    from ..match.geometry import precompute_v_loop_distances, resolve_v_alleles
    from ..runner.annotation import _validate_output_paths

    if args.target_interface_weight and args.locus != "paired":
        raise ValueError("--target-interface-weight requires a paired rectangle")
    if not args.target_matrix and (args.target_v_regions != "cdr12plus" or
                                   args.target_position_weighting != "uniform" or args.target_interface_weight):
        raise ValueError("target geometry options require --target-matrix")
    if args.contact_statistic != "prevalence" and not args.contact_partner:
        raise ValueError("--contact-statistic requires --contact-partner")

    inputs = args.rectangle.resolve()
    prefix = _validate_output_paths(args.output_prefix, [inputs], suffixes=(".scores.tsv", ".manifest.json"))
    scores_path = Path(str(prefix) + ".scores.tsv")
    manifest_path = Path(str(prefix) + ".manifest.json")
    if scores_path.exists() or manifest_path.exists():
        raise FileExistsError("score-targets requires a fresh output prefix")
    digest = sha256(inputs)
    with np.load(inputs, allow_pickle=False) as data:
        fields = ("query_id", "reference_key", "native", "query_junction", "reference_junction",
                  "query_v", "reference_v")
        if set(fields) - set(data.files) or set(data.files) - set(fields) - {"background", "source_log2"}:
            raise ValueError("rectangle requires " + ", ".join(fields))
        ids, keys, native, q_seq, r_seq, q_v, r_v = (data[name] for name in fields)

    if native.ndim != 2:
        raise ValueError("native distances must be a matrix")
    queries, references = native.shape
    chains = CHAINS[args.locus]
    receptor_axes = ((q_seq, queries), (r_seq, references), (q_v, queries), (r_v, references))
    if (ids.shape != (queries,) or keys.shape != (references,) or
            any(axis.shape != (size, len(chains)) or axis.dtype.kind != "U" for axis, size in receptor_axes)):
        raise ValueError("query, reference and distance rectangle axes must agree")
    if any(axis.dtype.kind != "U" or np.any(axis == "") or len(np.unique(axis)) != len(axis)
           for axis in (ids, keys)):
        raise ValueError("query and reference identifiers must be nonempty unique Unicode strings")
    if native.dtype.kind not in "fiu" or np.isnan(native).any() or np.any(native < 0):
        raise ValueError("native distances must be nonnegative and may not contain NaN")

    context = precompute_v_loop_distances(species=args.species,
                                          contact_partner=args.contact_partner,
                                          contact_statistic=args.contact_statistic)
    valid = []
    indices = []
    for junctions, genes in ((q_seq, q_v), (r_seq, r_v)):
        keep = np.ones(len(junctions), dtype=bool)
        alleles = []
        for column, chain in enumerate(chains):
            locus = "TRA" if chain == "a" else "TRB"
            resolved = resolve_v_alleles(genes[:, column].tolist(), context["model"], locus=locus)
            seq = pl.Series(junctions[:, column], dtype=pl.String)
            keep &= (resolved.is_not_null() & (seq.str.len_chars() >= 5) & seq.str.contains(AA_PATTERN)).to_numpy()
            alleles.append(resolved.to_list())
        valid.append(np.flatnonzero(keep))
        indices.append(alleles)
    correction = np.zeros(native.shape)
    for column, chain in enumerate(chains):
        axis, region_cost = _regional_corrections(context, "TRA" if chain == "a" else "TRB")
        qi, ri = (np.searchsorted(axis, [a[column][i] for i in rows])
                  for a, rows in zip(indices, valid, strict=True))
        correction[np.ix_(*valid)] += region_cost[np.ix_(qi, ri)]

    target = None
    if args.target_matrix:
        target = recomputed_target(args.species, args.target_matrix, chains, q_seq, r_seq,
                                   indices, valid, native, correction,
                                   contact_partner=args.contact_partner,
                                   contact_statistic=args.contact_statistic,
                                   position_weighting=args.target_position_weighting,
                                   interface_weight=args.target_interface_weight,
                                   v_regions=args.target_v_regions)

    exact = np.full(native.shape, args.exclude_exact, dtype=bool)
    if args.exclude_exact:
        for column in range(len(chains)):
            exact &= np.equal.outer(q_seq[:, column], r_seq[:, column])
    native_scores, scores = fixed_target_scores(native, correction, exact, target=target)
    if sha256(inputs) != digest:
        raise ValueError("fixed target rectangle changed during scoring")

    def finite(values):
        return pl.Series(values).replace(-np.inf, None)

    prefix.parent.mkdir(parents=True, exist_ok=True)
    pl.DataFrame({"query_id": ids, "native_score": finite(native_scores), "score": finite(scores)}).write_csv(
        scores_path, separator="\t")
    manifest_path.write_text(json.dumps({
        "score_model": "vdjmatch", "locus": args.locus, "species": args.species, "rectangle_sha256": digest,
        "queries": queries, "target_keys": references, "score_sha256": sha256(scores_path),
        "exact_hits_excluded": args.exclude_exact,
        "contact_partner": args.contact_partner,
        "contact_statistic": args.contact_statistic if args.contact_partner else None,
        "target_matrix": args.target_matrix,
        "target_position_weighting": args.target_position_weighting if args.target_matrix else None,
        "target_v_regions": args.target_v_regions if args.target_matrix else None,
        "target_interface_weight": (args.target_interface_weight
                                    if args.target_matrix and args.locus == "paired" else None),
        "target_coordinates": int(native.size),
        "recomputed_coordinates": int(len(valid[0]) * len(valid[1])) if args.target_matrix else 0,
    }, indent=2) + "\n")
    return 0
