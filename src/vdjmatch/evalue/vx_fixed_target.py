"""Frozen evidence on an aligned query-by-target-key distance rectangle."""

import numpy as np

from .competitive import reduced_hits


def fixed_target_scores(native, correction, exact, background, source_log2, rules, chains,
                        target=None, proximity=None):
    """Return native and vX scores while masking exact hits only.

    ``proximity`` turns the nearest distance into evidence; unset, the deployed negation
    applies and the score is bitwise the deployed one.

    ``target`` replaces ``native + correction`` on the target side only. The comparator's
    own score, which query is supported at all, and the competing-distance background stay
    on ``native``, so an alternate geometry is measured against a fixed competitor term
    rather than against itself.
    """
    if not native.shape[1]:
        return tuple(np.full(len(native), -np.inf) for _ in range(2))
    eligible = np.where(exact, np.inf, native)
    native_score = -eligible.min(axis=1)
    supported = np.isfinite(native_score)
    scored = (eligible if target is None else np.where(exact, np.inf, target))[supported]
    if target is None:
        scored = scored + correction[supported]
    target = scored - rules["source_bonus"] * source_log2
    width = min(2, target.shape[1])
    hits = np.partition(target, width - 1, axis=1)[:, :width]
    first = hits[:, 0]
    second = first if width == 1 else np.where(np.isfinite(hits[:, 1]), hits[:, 1], first)
    candidate = np.full(len(native), -np.inf)
    candidate[supported] = reduced_hits(first, second, background[supported], rules, chains,
                                        proximity=proximity)
    return native_score, candidate


def recomputed_target(species, matrix, chains, q_seq, r_seq, indices, valid,
                      native, correction, *, contact_partner=None,
                      contact_statistic="prevalence", position_weighting="uniform",
                      interface_weight=0.0, v_regions="cdr12plus"):
    """Our own target distance under ``--target-matrix``, in the deployed table's unit.

    The replacement covers the coordinates whose V call and junction the model resolves;
    everywhere else the supplied comparator distance is kept, so the rectangle stays
    complete and the fallback is counted in the manifest rather than hidden.

    ``position_weighting="ndn"`` shapes the junction term by
    :func:`regions.ndn_weights` -- non-templated share times informativeness, at mean one
    over the trimmed core, so the arm changes the term's shape and not its scale. The
    fixed-target rectangle carries junctions and V calls but no J call, so the J-side
    retention falls back to flat and the V-side still shapes the profile.

    ``"auto"`` applies that shaping per chain, where the locus recombines through a D
    segment and the junction therefore carries two independent non-templated inserts rather
    than one. :func:`regions.shapes_the_junction` owns the rule and reads it off the
    recombination model, so on a paired rectangle beta is shaped and alpha is not.

    ``interface_weight`` adds the measured alpha--beta contact term, which exists only
    when both chains are scored together and is therefore silently absent on a
    single-chain rectangle rather than approximated there.

    ``v_regions="cdr12plus-mhc"`` extends the germline term to the MHC-facing IMGT
    positions the loop fields omit -- it *adds* positions the deployed term never scores,
    which is a different operation from reweighting the ones it does, and the two were
    measured to behave differently.
    """
    from ..cli.paired_vx_base import _regional_corrections
    from ..match.geometry import (distance_matrix, paired_distance_matrix,
                                  precompute_v_loop_distances)

    # The candidate carries the contact weighting too, so the two arms compose: the target
    # side is then scored with this table *and* this germline weighting, which is what a
    # combined rule means. With no partner this is the deployed per-region correction.
    candidate = precompute_v_loop_distances(species=species, matrix=matrix,
                                            contact_partner=contact_partner,
                                            contact_statistic=contact_statistic,
                                            v_regions=v_regions)
    rows, cols = valid
    target = native + correction
    if not len(rows) or not len(cols):
        return target
    geometry = paired_distance_matrix if len(chains) == 2 else distance_matrix
    scale = 4 / candidate["distance_units"][0]
    reference = [[r_seq[i, column] for i in cols] for column in range(len(chains))]
    reference_v = [[indices[1][column][i] for i in cols] for column in range(len(chains))]
    if position_weighting not in ("uniform", "ndn", "auto"):
        raise ValueError("target position weighting must be uniform, ndn or auto")
    loci = ["TRA" if chain == "a" else "TRB" for chain in chains]
    if position_weighting == "auto":
        from ..match.regions import shapes_the_junction
        shaped = [shapes_the_junction(locus, species) for locus in loci]
    else:
        shaped = [position_weighting == "ndn"] * len(loci)
    weighted = any(shaped)
    extra = {}
    if len(chains) == 2 and interface_weight:
        extra["interface_weight"] = interface_weight
    reference_profiles = ([_ndn_profiles(reference[c], reference_v[c], loci[c])
                           if shaped[c] else [None] * len(cols)
                           for c in range(len(chains))] if weighted else None)
    if weighted:
        names = (["query_profiles"], ["query_profiles_alpha", "query_profiles_beta"])[len(chains) - 1]
        refs = (["reference_profiles"],
                ["reference_profiles_alpha", "reference_profiles_beta"])[len(chains) - 1]
        for name, profile in zip(refs, reference_profiles):
            extra[name] = profile
    regions = [_regional_corrections(candidate, "TRA" if chain == "a" else "TRB")
               for chain in chains]
    step = max(1, 4_000_000 // len(cols))
    for start in range(0, len(rows), step):
        block_rows = rows[start:start + step]
        query = [[q_seq[i, column] for i in block_rows] for column in range(len(chains))]
        query_v = [[indices[0][column][i] for i in block_rows] for column in range(len(chains))]
        if weighted:
            for name, c in zip(names, range(len(chains))):
                extra[name] = (_ndn_profiles(query[c], query_v[c], loci[c]) if shaped[c]
                               else [None] * len(block_rows))
        block = np.asarray(geometry(*query, *reference, *query_v, *reference_v,
                                    species=species, matrix=matrix,
                                    v_loop_distances=candidate, allow_short=True, **extra),
                           dtype=float)
        for column, (axis, region_cost) in enumerate(regions):
            qi = np.searchsorted(axis, query_v[column])
            ri = np.searchsorted(axis, reference_v[column])
            block += region_cost[np.ix_(qi, ri)]
        target[np.ix_(block_rows, cols)] = block * scale
    return target


def _ndn_profiles(junctions, v_calls, locus):
    """One :func:`regions.ndn_weights` row per junction, with the J call unknown."""
    from ..match.regions import ndn_weights

    return [ndn_weights(len(j), v, None, locus) for j, v in zip(junctions, v_calls)]
