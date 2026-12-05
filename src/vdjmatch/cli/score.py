"""Replay the frozen VDJmatch receptor score from a VDJdb snapshot."""
from pathlib import Path

from . import cpu_budget
from .rule_options import DEFAULT_RULE, add_rule_options, resolve_matrix
from ..config import NEIGHBORHOOD_ARMS, TRANSFER_DISTANCE_UNITS


REGION_WEIGHTS = {"cdr1": 1 + 1 / 256, "cdr2": 3 / 4 + 1 / 256, "cdr25": 3 / 2 + 1 / 256}

#: One maximal substitution in the deployed clipped table. A graded table such as
#: ``vdjam`` puts the same substitution at 1885, so a constant written as a bare number
#: here means something different under a different table.
DEPLOYED_UNIT = 4

#: The lane constants that carry distance, in *maximal substitutions* rather than in raw
#: units, so the scoring rule means the same thing whatever substitution table the
#: geometry uses. ``margin_per_chain`` is a distance; ``source_bonus`` multiplies a count
#: in bits and is subtracted from a distance, so it is a distance per bit. The other three
#: are dimensionless (a ratio, a ratio, a rank) and do not scale.
DISTANCE_SCALED = ("margin_per_chain", "source_bonus")
LANE_CONSTANTS = {
    "paired": {"margin_per_chain": 3 / 2, "margin_penalty": 1 / 40, "second_hit_gap_weight": -1 / 10,
               "background_rank": 1, "source_bonus": 0},
    "TRA": {"margin_per_chain": 3, "margin_penalty": 1 / 10, "second_hit_gap_weight": -1 / 10,
            "background_rank": 8, "source_bonus": 0},
    "TRB": {"margin_per_chain": 17 / 16, "margin_penalty": 1 / 4, "second_hit_gap_weight": 1 / 160,
            "background_rank": 1, "source_bonus": 9 / 128},
}


def lane_rules(locus, unit=DEPLOYED_UNIT):
    """Resolve a lane's constants against the geometry's own maximal substitution."""
    rule = dict(LANE_CONSTANTS[locus])
    for key in DISTANCE_SCALED:
        rule[key] = rule[key] * unit
    return rule


def literal_min_score(unit=DEPLOYED_UNIT):
    """One maximum-cost weighted junction edit per chain in the paired score."""
    return -(2 * 3) * unit


#: The deployed resolution, kept as a module constant because the frozen replays and the
#: published cutoffs are written in it.
RULES = {locus: lane_rules(locus) for locus in LANE_CONSTANTS}
CHAINS = {"paired": "ab", "TRA": "a", "TRB": "b"}
JUNCTION_COLUMNS = {"a": "junction_aa_alpha", "b": "junction_aa_beta"}
V_CALL_COLUMNS = {"a": "v_call_alpha", "b": "v_call_beta"}
LITERAL_MIN_SCORE = literal_min_score()


def register(subparsers):
    parser = subparsers.add_parser("score", help=__doc__)
    parser.add_argument("queries", type=Path, help="AIRR query table")
    parser.add_argument("--species", choices=("mouse", "human"), default="mouse")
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
    parser.add_argument("--withhold-peptides", type=Path, help="TSV of query_id, epitope to withhold across restrictions")
    parser.add_argument("--maxima-only", action="store_true",
                        help="Export complete-query winner scores and ties without the per-target matrix")
    parser.add_argument("--neighborhood", choices=NEIGHBORHOOD_ARMS,
                        help="Experimental unweighted catalogue enrichment with native CDR1/2/3 distances")
    parser.add_argument("--neighborhood-distance", choices=("native", "hamming", "levenshtein", "edit-bridge", "affine-cdr3"),
                        help="Distance for the experimental neighborhood replay (default: native)")
    parser.add_argument("--neighborhood-cost-table", type=Path,
                        help="Explicit integer substitution-cost TSV for native neighborhood geometry")
    parser.add_argument("--search-targets", type=Path,
                        help="Neighborhood replay: restrict winning labels to exact pMHC tuples in a TSV")
    add_rule_options(parser)
    parser.add_argument("--calibrated-distance", action="store_true",
                        help="Replay historical C1 pair-distance lookup (experimental; units and memberships can differ from the search)")
    parser.add_argument("--reference-balanced", action="store_true",
                        help="Apply source weights and median centering to the human inverse-rank replay")
    parser.add_argument("--paired-marginals", action="store_true",
                        help="Add one-third same-target marginal support to the paired neighborhood score")
    parser.add_argument("--with-runner-up", action="store_true",
                        help="Export the exact second-largest label score with --maxima-only")
    parser.add_argument("--tie-policy", choices=("abstain", "literal"), default="abstain",
                        help="Paired maxima only: resolve a sufficiently strong tie with a literal nearest hit")
    parser.add_argument("--threads", type=cpu_budget, default="0")
    parser.add_argument("--output-dir", type=Path, required=True, help="Fresh directory for paired motif rank inputs")
    parser.set_defaults(func=main)


def _reference_keys(raw, model, locus):
    import polars as pl
    from ..evalue.equal_tail import _eligible, _prepare
    from ..evalue.paired import build_paired_ref

    original = raw.columns[:raw.columns.index("complex_id")]
    if "complex.id" in original:
        raw = raw.unique(subset=original, maintain_order=True)
    chains = CHAINS[locus]
    if locus == "paired":
        rows = build_paired_ref(raw).rename(
            {"alpha": "cdr3a", "beta": "cdr3b", "v_alpha": "va", "v_beta": "vb"})
    else:
        rows = raw.filter((pl.col("gene") == locus) & pl.col("reference_valid").fill_null(False))
        rows = rows.rename({"cdr3": "cdr3" + chains, "v": "v" + chains})
    rows = _prepare(rows, chains, model).filter(_eligible(chains, "native", 5))
    key = [field + chain for field in ("cdr3", "native") for chain in chains]
    fixed = rows.select(key).unique(maintain_order=True).with_row_index("reference_key")
    return rows.join(fixed, on=key, validate="m:1", maintain_order="left"), fixed


def _declared_targets(rows):
    import polars as pl
    from ..aggregate.candidates import PMHC

    return (rows.select(PMHC).unique().drop_nulls()
            .filter(pl.all_horizontal(pl.col(*PMHC).str.strip_chars() != "")).sort(PMHC))


def _reference_catalogue(raw, model, *, species="mouse", locus="paired", background_memberships=False,
                         allow_empty=False, literal_ties=False, target_filter=None, declared_axis=None):
    rows, fixed = _reference_keys(raw, model, locus)
    return _catalogue(rows, fixed, species=species, locus=locus, background_memberships=background_memberships,
                      allow_empty=allow_empty, literal_ties=literal_ties, target_filter=target_filter,
                      declared_axis=declared_axis)


def _catalogue(rows, fixed, *, species, locus, background_memberships=False,
               allow_empty=False, literal_ties=False, target_filter=None, declared_axis=None):
    import numpy as np
    import polars as pl
    from .historical import assayed_targets
    from ..aggregate.candidates import PMHC
    from ..db.schema import mhc_compatible

    if declared_axis is None:
        declared_axis = _declared_targets(rows)
    declared = declared_axis.with_row_index("query_id").with_columns(pl.lit(species).alias("species"))
    if target_filter is not None:
        declared = declared.filter(target_filter)
    if declared.is_empty() and not allow_empty:
        raise ValueError(f"{species} reference has no eligible {locus} pMHC targets")
    restrictions = ["mhc_a", "mhc_b", "mhc_class"]
    background_rows = rows.select("reference_key", *PMHC).partition_by(
        "mhc_class", as_dict=True, maintain_order=True,
    )
    pools = {}
    for a, b, cls in declared.select(restrictions).unique().iter_rows():
        pools[a, b, cls] = background_rows.get((cls,), rows.head(0)).filter(
            mhc_compatible("mhc_a", a) & mhc_compatible("mhc_b", b)
        ).select("reference_key", "epitope")
    groups, backgrounds = [], []
    literal_keys = [] if literal_ties else None
    sources = [] if locus == "TRB" else None
    for target, _, selected in assayed_targets(declared.select("query_id"), declared, rows, species):
        if sources is None:
            members = selected["reference_key"].unique().sort().to_numpy()
        else:
            counts = selected.group_by("reference_key").agg(
                pl.col("reference_id").drop_nulls().n_unique().alias("sources")).sort("reference_key")
            members = counts["reference_key"].to_numpy()
            sources.append(np.log2(np.maximum(1, counts["sources"].to_numpy())))
        pool = pools[tuple(target[field] for field in restrictions)]
        compatible = pool.filter(pl.col("epitope") != target["epitope"])
        groups.append(members)
        if literal_keys is not None:
            literal_keys.append(selected.filter(
                pl.col("mhc_a").eq(target["mhc_a"]), pl.col("mhc_b").eq(target["mhc_b"])
            )["reference_key"].unique().to_numpy())
        if background_memberships:
            backgrounds.append((compatible["reference_key"].to_numpy(), compatible["epitope"].to_numpy()))
        else:
            backgrounds.append(compatible["reference_key"].unique().sort().to_numpy())
    return fixed, declared.select(PMHC), groups, backgrounds, sources, literal_keys


def _withholding_folds(path, query_ids, reference_peptides):
    import polars as pl
    from ..io.airr import _read_table

    frame = _read_table(path)
    if {"query_id", "epitope"} - set(frame.columns):
        raise ValueError("withholding requires query_id and epitope columns")
    frame = frame.select(pl.col("query_id", "epitope").cast(pl.String))
    if set(frame["query_id"]) != set(query_ids) or not set(frame["epitope"]) <= reference_peptides:
        raise ValueError("withholding requires every query ID and only known reference peptides")
    by_query = dict(frame.group_by("query_id").agg(pl.col("epitope").unique().sort()).iter_rows())
    folds = {}
    for i, query_id in enumerate(query_ids):
        folds.setdefault(tuple(by_query[query_id]), []).append(i)
    return folds


def _withheld_scores(queries, fixed, targets, groups, backgrounds, context, *, folds, threads, exclude_exact,
                     distance_options=None):
    import numpy as np

    result = np.full((queries.height, targets.height), -np.inf)
    for excluded, rows in folds.items():
        columns = np.flatnonzero(~targets["epitope"].is_in(excluded).to_numpy())
        if not len(columns):
            continue
        remaining = []
        for column in columns:
            keys, peptide = backgrounds[column]
            remaining.append(np.unique(keys[~np.isin(peptide, excluded)]))
        result[np.ix_(rows, columns)] = _base_scores(
            queries[rows], fixed, [groups[column] for column in columns], remaining, context,
            threads=threads, exclude_exact=exclude_exact, distance_options=distance_options)
    return result


def _regional_corrections(context, locus):
    """How much the scored V-loop term differs from the native unit-weighted sum.

    The native engine sums every aligned V-loop column at unit weight; this is the
    correction laid on top of it. Deployed, that correction is the three hand-set
    ``REGION_WEIGHTS``. When the context was built with a ``contact_partner`` it is instead
    the measured per-IMGT-position contact table, as one difference over all three loops --
    so the measured arm can move weight *between* CDR1, CDR2 and CDR2.5 as the region
    weights do, and not only within each.
    """
    from ..match.geometry import _v_loop_groups

    alleles = context["tables"][locus][0]
    if context.get("contact_partner"):
        weights = context["contact_weights"][locus]
        shaped, indices = _v_loop_groups(alleles.tolist(), context["model"],
                                         context["costs"], column_weights=weights)
        flat, flat_indices = _v_loop_groups(alleles.tolist(), context["model"],
                                            context["costs"])
        if not (indices == flat_indices).all():
            raise AssertionError("weighted and unit V-loop tables disagree on allele order")
        difference = shaped.astype(float) - flat.astype(float)
        return alleles, difference[indices[:, None], indices]
    correction = 0
    for region, weight in REGION_WEIGHTS.items():
        partial = {gene: {name: entry[name] if name == region else "" for name in REGION_WEIGHTS}
                   for gene, entry in context["model"].items()}
        distance, indices = _v_loop_groups(alleles.tolist(), partial, context["costs"])
        correction = correction + (weight - 1) * distance[indices[:, None], indices]
    return alleles, correction


def _experimental_distances(sequences, refs, alleles, ref_alleles, native_options, rule, affine_options):
    from ..match.alignment import affine_blosum62_distance_matrix, junction_distance_matrix
    from ..match.geometry import distance_matrix, paired_distance_matrix

    lanes = list(zip(sequences, refs, alleles, ref_alleles, strict=True))
    threads = native_options["threads"]
    if rule == "affine-cdr3":
        loops = 0
        for query, reference, query_v, reference_v in lanes:
            native, junction = distance_matrix(
                query, reference, query_v, reference_v, return_cdr3=True, **native_options,
            )
            loops = loops + (native - junction)
        result = loops.astype(float)
        for query, reference in zip(sequences, refs, strict=True):
            result += affine_blosum62_distance_matrix(
                [value[3:-2] for value in query], [value[3:-2] for value in reference],
                threads=threads, **affine_options,
            )
        return result

    edit = sum(junction_distance_matrix(query, reference, method="levenshtein" if rule == "edit-bridge" else rule,
                                        query_v=query_v, reference_v=reference_v, v_penalty=1, threads=threads)
               for query, reference, query_v, reference_v in lanes)
    if rule != "edit-bridge":
        return edit
    native = paired_distance_matrix if len(lanes) == 2 else distance_matrix
    return native(*sequences, *refs, *alleles, *ref_alleles, **native_options) + edit / (1 + edit)


def _junction_codes(sequences):
    """Dense integer codes for junction strings, in first-appearance order.

    np.equal.outer over object-dtype string lists compares every (query,
    reference) pair in Python; over the integer codes it is one C loop.
    Measured 8.4x on a 2,000 x 20,000 plane with the map rebuilt each time,
    and callers build the reference side once outside their block loop.
    """
    import numpy as np

    codes = {name: i for i, name in enumerate(dict.fromkeys(sequences))}
    return codes, np.fromiter((codes[name] for name in sequences), dtype=np.int64, count=len(sequences))


def _coded(codes, sequences, missing=-1):
    """Code *sequences* against an existing map; unseen strings match nothing."""
    import numpy as np

    return np.fromiter((codes.get(name, missing) for name in sequences), dtype=np.int64, count=len(sequences))


def _distance_blocks(queries, fixed, context, *, threads, exclude_exact, columns, locus, native_only=False,
                     scoring_geometry="native", affine_options=None, cost_table_scale=None,
                     position_weighting="uniform", interface_weight=0.0):
    """Query-by-reference distance blocks, under the run's declared scoring rule.

    ``position_weighting`` and ``interface_weight`` are the same two terms the
    fixed-rectangle path takes, resolved by the same :mod:`vdjmatch.match.score_rule`, so
    the ordinary search scores what a matched comparison scores.
    """
    import numpy as np
    from ..evalue.equal_tail import _eligible
    from ..match.geometry import distance_matrix, paired_distance_matrix
    from ..match.score_rule import (block_extras, junction_shaping, loci_for,
                                    profiles_or_flat)

    chains = CHAINS[locus]
    loci = loci_for(chains)
    shaped = junction_shaping(position_weighting, context.get("species", "mouse"), loci)
    if (any(shaped) or interface_weight) and scoring_geometry != "native":
        raise ValueError("a shaped junction and the paired interface need the native geometry")
    distance = paired_distance_matrix if locus == "paired" else distance_matrix
    native_options = dict(species=context.get("species", "mouse"), threads=threads, v_loop_distances=context,
                          allow_short=True)
    if "matrix" in context:
        native_options["matrix"] = context["matrix"]
    eligible = queries.with_row_index("_i").filter(_eligible(chains, "native", 5))
    tables = [] if native_only else [
        _regional_corrections(context, "TRA" if chain == "a" else "TRB") for chain in chains
    ]
    refs = [fixed["cdr3" + chain].to_list() for chain in chains]
    ref_alleles = [fixed["native" + chain].to_list() for chain in chains]
    # The reference side does not change between blocks, so its profiles are built once.
    reference_profiles = [profiles_or_flat(shaped[c], refs[c], ref_alleles[c], loci[c])
                          for c in range(len(chains))]
    if cost_table_scale is not None and not eligible.is_empty():
        bound = 0
        for chain, sequences in zip(chains, refs, strict=True):
            longest = max(max(map(len, sequences)), eligible["cdr3" + chain].str.len_chars().max())
            locus_table = context["tables"]["TRA" if chain == "a" else "TRB"][1]
            bound += 3 * context["distance_units"][0] * longest + int(locus_table.max())
        if bound > np.iinfo(np.int32).max:
            raise ValueError("cost table and junction lengths exceed the native integer distance range")
    exact_codes = [_junction_codes(chain_refs) for chain_refs in refs] if exclude_exact else None
    ri = [] if native_only else [
        np.searchsorted(axis, values) for (axis, _), values in zip(tables, ref_alleles, strict=True)
    ]
    for part in eligible.iter_slices(max(1, 4_000_000 // columns)):
        if not part.height:
            continue
        sequences = [part["cdr3" + chain].to_list() for chain in chains]
        alleles = [part["native" + chain].to_list() for chain in chains]
        if scoring_geometry == "native":
            extras = block_extras(
                shaped, chains, interface_weight=interface_weight,
                query=[profiles_or_flat(shaped[c], sequences[c], alleles[c], loci[c])
                       for c in range(len(chains))],
                reference=reference_profiles)
            native = distance(*sequences, *refs, *alleles, *ref_alleles,
                              **native_options, **extras).astype(float)
        else:
            native = _experimental_distances(
                sequences, refs, alleles, ref_alleles, native_options, scoring_geometry, affine_options,
            )
        if exclude_exact:
            # A paired hit is exact only when both chains match, so chains intersect.
            exact = None
            for (codes, ref_codes), chain_sequences in zip(exact_codes, sequences, strict=True):
                matched = np.equal.outer(_coded(codes, chain_sequences), ref_codes)
                exact = matched if exact is None else exact & matched
            native[exact] = np.inf
        if native_only:
            native[native < 0] = np.inf
            if cost_table_scale is not None:
                native /= cost_table_scale
            yield part["_i"].to_numpy(), native, native
            continue
        correction = np.zeros(native.shape)
        for (axis, table), values, j in zip(tables, alleles, ri, strict=True):
            correction += table[np.ix_(np.searchsorted(axis, values), j)]
        yield part["_i"].to_numpy(), native, native + correction


def _competitor(distances, rank):
    import numpy as np

    width = distances.shape[1]
    if not width:
        return np.full(len(distances), np.inf)
    if rank == 1:
        return distances.min(axis=1)
    index = min(rank, width) - 1
    return np.partition(distances, index, axis=1)[:, index]


def _native_shortlist(native):
    import numpy as np

    width = min(64, native.shape[1])
    if not width:
        return None
    indices = np.argpartition(native, width - 1, axis=1)[:, :width].copy()
    return indices, np.take_along_axis(native, indices, axis=1)


def _shortlisted_competitor(native, rows, background, rank, shortlist):
    """Find the requested rank from a sorted catalogue's native top keys when possible."""
    import numpy as np

    if shortlist is None or not isinstance(background, np.ndarray) or len(background) < rank:
        return _competitor(native[np.ix_(rows, background)], rank)
    indices, distances = (values[rows] for values in shortlist)
    positions = np.searchsorted(background, indices)
    present = (positions < len(background)) & (background[np.minimum(positions, len(background) - 1)] == indices)
    enough = np.count_nonzero(present, axis=1) >= rank
    result = _competitor(np.where(present, distances, np.inf), rank)
    if not enough.all():
        result[~enough] = _competitor(native[np.ix_(rows[~enough], background)], rank)
    return result


def _base_scores(queries, fixed, groups, backgrounds, context, *, threads, exclude_exact,
                 locus="paired", sources=None, distance_options=None):
    import numpy as np
    from ..evalue.competitive import reduced_hits

    result = np.full((queries.height, len(groups)), -np.inf)
    if not len(groups):
        return result
    rule = RULES[locus]
    for rows, native, hits in _distance_blocks(queries, fixed, context, threads=threads,
                                               exclude_exact=exclude_exact, columns=fixed.height, locus=locus,
                                               **(distance_options or {})):
        shortlist = _native_shortlist(native)
        block_rows = np.arange(len(rows))
        for column, (members, background) in enumerate(zip(groups, backgrounds, strict=True)):
            competitor = _shortlisted_competitor(native, block_rows, background, rule["background_rank"], shortlist)
            index = min(1, len(members) - 1)
            target_hits = hits[:, members]
            if sources is not None:
                target_hits -= rule["source_bonus"] * sources[column]
            top = np.partition(target_hits, index, axis=1)[:, :index + 1]
            first = top[:, 0]
            supported = np.isfinite(first)
            second = top[:, 1] if index else first
            second = np.where(np.isfinite(second), second, first)
            result[rows[supported], column] = reduced_hits(
                first[supported], second[supported], competitor[supported], rule, len(CHAINS[locus]))
    return result


def _source_exact_masks(raw, model, fixed, targets, groups, backgrounds, *, species, locus, source):
    """Compare membership provenance on the fixed target axis."""
    import numpy as np
    import polars as pl

    from_source = pl.col("reference_id").eq(source).fill_null(False)
    if raw.filter(from_source & (pl.col("gene") == locus)).is_empty():
        raise ValueError("source-exact mask requires a matching reference source in the selected locus")
    independent, _, members, controls, _, _ = _reference_catalogue(
        raw.filter(~from_source), model, species=species, locus=locus, declared_axis=targets,
    )
    chain = CHAINS[locus]
    keys = ["cdr3" + chain, "native" + chain]
    index = independent.select(keys).join(fixed, on=keys, validate="1:1", maintain_order="left")
    if index["reference_key"].null_count():
        raise ValueError("independently supported source keys must belong to the fixed catalogue")
    indices = index["reference_key"].to_numpy()
    return [
        (np.setdiff1d(group, indices[other_group]), np.setdiff1d(background, indices[other_background]))
        for group, background, other_group, other_background in zip(
            groups, backgrounds, members, controls, strict=True
        )
    ]


def _search_target_indices(path, targets):
    import polars as pl
    from ..aggregate.candidates import PMHC
    from ..io.airr import _read_table

    frame = _read_table(path)
    if set(PMHC) - set(frame.columns):
        raise ValueError("--search-targets requires epitope, mhc_a, mhc_b and mhc_class columns")
    frame = frame.select(pl.col(*PMHC).cast(pl.String))
    requested = set(frame.iter_rows())
    if not requested or len(requested) != frame.height or any(
        not value or value != value.strip() for row in requested for value in row
    ):
        raise ValueError("--search-targets requires nonempty, unique exact pMHC tuples")
    selected = [index for index, row in enumerate(targets.iter_rows()) if row in requested]
    if len(selected) != len(requested):
        raise ValueError("--search-targets contains pMHC tuples absent from the catalogue")
    return selected


def _column_calibration(evidence, peptide, record_path):
    """Bind one target's own calibrated curve for a scoring column.

    :class:`~vdjmatch.evalue.calibration.DistanceEvidence` falls back to the *pooled*
    curve when called without a target, and the module's own measurement says the
    pooled curve under-charges distance by several bits. So the target is bound here,
    per column, and a target the calibration never saw is recorded rather than
    silently pooled.
    """
    if evidence is None:
        return None
    if peptide in evidence.targets:
        return lambda distances, _e=evidence, _p=peptide: _e.bits(distances, _p)
    record_path("calibration:pooled-fallback")
    return lambda distances, _e=evidence: _e.bits(distances)


def _catalogue_calibration(fixed, groups, peptides, context, *, locus, threads,
                           cost_table_scale=None):
    """Build the per-target distance-to-bits map on the fixed reference catalogue.

    Calibrated on the catalogue and not on an assay, so it does not consume the benchmark,
    and in the geometry the search runs in, so the map cannot drift off the distance it
    explains. Bin width is read off the catalogue's own occupancy
    (:func:`~vdjmatch.evalue.calibration.unit_edges`) rather than chosen.
    """
    import numpy as np

    from ..evalue.calibration import calibrate_catalogue

    chains = CHAINS[locus]
    label = np.full(fixed.height, -1)
    for index, members in enumerate(groups):
        label[members] = index
    labelled = np.flatnonzero(label >= 0)
    if len(labelled) < 2:
        raise ValueError("a calibrated distance needs at least two labelled catalogue keys")
    rows = fixed[labelled]
    geometry = dict(species=context.get("species", "mouse"), threads=threads,
                    v_loop_distances=context, allow_short=True)
    if cost_table_scale is not None:
        geometry["matrix"] = context["matrix"]
    second = None
    if len(chains) == 2:
        second = (rows["cdr3" + chains[1]].to_list(), rows["native" + chains[1]].to_list())
    return calibrate_catalogue(
        rows["cdr3" + chains[0]].to_list(), rows["native" + chains[0]].to_list(),
        [peptides[i] for i in label[labelled]], second_chain=second, **geometry)


def _write_calibration_report(calibrations, output_dir):
    """Record what the calibration measured, which is what a replay has to report.

    Writes into an existing run directory and does not create one. Creating it here is
    what made every ``--calibrated-distance`` run die at the end: the calibration is
    computed before scoring, so the report landed first and the deliberate
    ``out.mkdir(exist_ok=False)`` that refuses to overwrite a finished run then found its
    own directory already present. The guard is right; the report just has to wait for it.
    """
    import polars as pl

    rows = []
    for lane, evidence in calibrations.items():
        for position, target in enumerate(evidence.targets):
            for b in range(evidence.curves.shape[1]):
                rows.append(dict(
                    lane=lane, target=str(target),
                    bin_low=float(evidence.edges[b]), bin_high=float(evidence.edges[b + 1]),
                    bits=float(evidence.curves[position, b]),
                    pooled_bits=float(evidence.pooled[b]),
                    shrinkage_weight=float(evidence.shrinkage[position, b]),
                    catalogue_pairs=float(evidence.pair_counts[b]),
                ))
    pl.DataFrame(rows).write_csv(output_dir / "calibration.tsv", separator="\t")


def _neighborhood_blocks(queries, fixed, targets, groups, backgrounds, context, *,
                         calibration=None,
                         arm, threads, exclude_exact, locus, columns, source_masks=None, distance_options=None,
                         target_indices=None, pool_weights=None, parallel_reduction=False):
    from concurrent.futures import ThreadPoolExecutor

    import numpy as np
    from threadpoolctl import threadpool_limits

    from seqtree import gapblock

    from ..evalue.neighborhood import _neighborhood_score, _ranked_neighborhood_score, record_path

    by_peptide = {}
    peptides = targets["epitope"]
    for peptide, members in zip(peptides, groups, strict=True):
        by_peptide.setdefault(peptide, []).append(members)
    if target_indices is not None:
        # Build the same-peptide exclusions from the full catalogue first.
        peptides = [peptides[i] for i in target_indices]
        groups = [groups[i] for i in target_indices]
        backgrounds = [backgrounds[i] for i in target_indices]
        if source_masks is not None:
            source_masks = [source_masks[i] for i in target_indices]
    excluded = {peptide: np.unique(np.concatenate(members)) for peptide, members in by_peptide.items()}
    controls = [np.setdiff1d(pool, excluded[peptide], assume_unique=True)
                for peptide, pool in zip(peptides, backgrounds, strict=True)]
    weights = None if pool_weights is None else pool_weights(fixed, targets, groups, controls, target_indices, locus)
    if source_masks is not None:
        masks = [(np.isin(members, own), np.isin(control, other))
                 for members, control, (own, other) in zip(groups, controls, source_masks, strict=True)]
    if target_indices is not None:
        relevant = np.unique(np.concatenate([*groups, *controls]))
        fixed = fixed[relevant]
        groups = [np.searchsorted(relevant, members) for members in groups]
        controls = [np.searchsorted(relevant, control) for control in controls]
    if source_masks is not None:
        junction = "cdr3" + CHAINS[locus]
        identities, ref_ids = _junction_codes(fixed[junction].to_list())
        reference_identity = ref_ids.tolist()
        query_ids = _coded(identities, queries[junction], missing=len(identities))
    # Empty paired lanes use the same slices of the prevalidated paired roster.
    if fixed.is_empty():
        for part in queries.with_row_index("_i").iter_slices(max(1, 4_000_000 // columns)):
            yield part["_i"].to_numpy(), np.full((part.height, len(groups)), -np.inf)
        return
    ranked = rank_rows = None
    options = distance_options or {}
    # Fractional and weighted sums retain the original NumPy reduction order.
    native_scores = (weights is None and options.get("scoring_geometry", "native") == "native"
                     and options.get("cost_table_scale") is None)
    if arm in ("inverse-rank", "inverse-rank-distinct", "inverse-rank-shell", "inverse-rank-taper", *TRANSFER_DISTANCE_UNITS):
        ranked_type = getattr(gapblock, "RankedNeighborhood", None)
        extended = hasattr(ranked_type, "control_bins")
        if extended or (ranked_type is not None and native_scores and source_masks is None):
            reduce_controls = native_scores or (weights is None and arm != "inverse-rank-taper")
            mask_options = {}
            if source_masks is not None:
                mask_options = dict(target_exact_masks=[own.tolist() for own, _ in masks],
                                    control_exact_masks=[other.tolist() for _, other in masks])
            ranked = ranked_type(groups, controls, **mask_options)
            offsets = ranked.rank_offsets
            result_budget = 64 * 1024 * 1024
            bytes_per_row = offsets[-1] * 5 * np.dtype(np.float64).itemsize
            if bytes_per_row:
                rank_rows = result_budget // bytes_per_row
                if not rank_rows:
                    ranked = None
    workers = min(threads, len(groups)) if parallel_reduction and target_indices is None else 1
    for rows, native, _ in _distance_blocks(queries, fixed, context, threads=threads,
                                            exclude_exact=exclude_exact, columns=columns, locus=locus, native_only=True,
                                            **options):
        scores = np.empty((len(rows), len(groups)))

        def reduce_part(part):
            identity_options = {} if source_masks is None else dict(
                query_identity=query_ids[rows[part]].tolist(),
                reference_identity=reference_identity,
            )
            if not reduce_controls:
                identity_options["include_control_aggregates"] = False
            return np.asarray(ranked.reduce(
                np.ascontiguousarray(native[part]), distinct=arm == "inverse-rank-distinct",
                taper_unit=1.0 if native_scores and arm == "inverse-rank-taper" else 0.0, threads=threads,
                max_result_bytes=result_budget, **identity_options,
            ))

        if ranked is not None and native_scores:
            record_path("reduce:ranked-native")
            # Keep paired/marginal distance block boundaries aligned across lanes.
            rank_step = rank_rows or len(rows)
            for start in range(0, len(rows), rank_step):
                part = slice(start, start + rank_step)
                aggregates = reduce_part(part)
                for column, (members, control) in enumerate(zip(groups, controls, strict=True)):
                    ranks = aggregates[:, offsets[column]:offsets[column + 1]]
                    scores[part, column] = _ranked_neighborhood_score(
                        ranks, len(members), len(control), arm,
                        calibration=_column_calibration(calibration, peptides[column], record_path))
            yield rows, scores
            continue
        aggregates = None
        if ranked is not None and (not rank_rows or len(rows) <= rank_rows):
            # Preserve the complete legacy block shape for NumPy and BLAS.
            aggregates = reduce_part(slice(None))
        weighted_bins = aggregates is not None and weights is not None and arm != "inverse-rank-taper"
        record_path("reduce:weighted-bins" if weighted_bins else
                    "reduce:ranked-aggregates" if aggregates is not None else "reduce:dense-plane")
        if weighted_bins:
            distances = np.ascontiguousarray(native)
            identity_options = {} if source_masks is None else dict(
                query_identity=query_ids[rows].tolist(), reference_identity=reference_identity,
            )

        def score_targets(start, stop):
            for column in range(start, stop):
                members, control = groups[column], controls[column]
                own = native[:, members]
                if source_masks is not None:
                    own[np.equal.outer(query_ids[rows], ref_ids[members]) & masks[column][0]] = np.inf
                ranks = None if aggregates is None else aggregates[:, offsets[column]:offsets[column + 1]]
                if ranks is not None and weights is None and arm != "inverse-rank-taper":
                    scores[:, column] = _ranked_neighborhood_score(
                        ranks, len(members), len(control), arm, target=own,
                        calibration=_column_calibration(calibration, peptides[column], record_path),
                    )
                    continue
                use_bins = weighted_bins and len(rows) * len(control) <= result_budget
                if use_bins:
                    # Preserve the Fortran ordering used by the legacy contractions.
                    other = np.asarray(ranked.control_bins(
                        distances, column, np.ascontiguousarray(ranks[:, :, 0]), **identity_options,
                    )).T
                else:
                    other = native[:, control]
                    if source_masks is not None:
                        other[np.equal.outer(query_ids[rows], ref_ids[control]) & masks[column][1]] = np.inf
                settings = {} if weights is None else weights[column]
                scores[:, column] = _neighborhood_score(
                    own, other, arm=arm, ranked=ranks, control_bins=use_bins,
                    calibration=_column_calibration(calibration, peptides[column], record_path),
                    **settings)

        if workers > 1:
            # Native distances are already complete. Share the plane and write disjoint score columns.
            span = (len(groups) + workers - 1) // workers
            starts = range(0, len(groups), span)
            stops = (min(start + span, len(groups)) for start in starts)
            with threadpool_limits(limits=1, user_api="blas"), ThreadPoolExecutor(max_workers=workers) as pool:
                list(pool.map(score_targets, starts, stops))
        else:
            score_targets(0, len(groups))
        yield rows, scores


def _collect_neighborhood(queries, blocks, labels, null_source, *, maxima_only):
    import numpy as np

    base = None if maxima_only else np.full((queries.height, len(labels)), -np.inf)
    maximum = np.full(queries.height, -np.inf)
    winners = np.zeros(queries.height, dtype=np.intp)
    tied = np.zeros(queries.height, dtype=bool)
    for rows, scores, *offset in blocks:
        maximum[rows], winners[rows], tied[rows] = _winning_scores(scores)
        if offset:
            maximum[rows] -= offset[0][:, 0]
        if base is not None:
            base[rows] = scores - offset[0] if offset else scores
    return base, _call_table(queries["query_id"], maximum, winners, tied, labels, null_source)


def _paired_neighborhood_catalogues(raw, model, species):
    import polars as pl
    from ..aggregate.candidates import PMHC

    lanes = {lane: _reference_keys(raw, model, lane) for lane in CHAINS}
    targets = pl.concat([_declared_targets(rows) for rows, _ in lanes.values()]).unique().sort(PMHC)
    if targets.is_empty():
        raise ValueError(f"{species} reference has no eligible pMHC targets")
    return {lane: _catalogue(rows, fixed, species=species, locus=lane, declared_axis=targets)
            for lane, (rows, fixed) in lanes.items()}


def _paired_neighborhood_components(queries, catalogues, context, *, arm, threads, exclude_exact,
                                    distance_options=None, target_indices=None, weaker=False,
                                    calibrations=None):
    import numpy as np
    from ..evalue.equal_tail import _eligible

    eligible = queries.with_row_index("_pair_row").filter(_eligible("ab", "native", 5))
    columns = max(max(fixed.height, targets.height) for fixed, targets, *_ in catalogues.values())

    def lane_blocks(lane):
        fixed, targets, groups, backgrounds, _, _ = catalogues[lane]
        return _neighborhood_blocks(
            eligible, fixed, targets, groups, backgrounds, context,
            arm=arm, threads=threads, exclude_exact=exclude_exact, locus=lane, columns=columns,
            distance_options=distance_options, target_indices=target_indices, parallel_reduction=weaker,
            calibration=None if calibrations is None else calibrations.get(lane),
        )

    original = eligible["_pair_row"].to_numpy()
    for (rows, linked), (alpha_rows, alpha), (beta_rows, beta) in zip(
        lane_blocks("paired"), lane_blocks("TRA"), lane_blocks("TRB"), strict=True
    ):
        if not np.array_equal(rows, alpha_rows) or not np.array_equal(rows, beta_rows):
            raise RuntimeError("paired and marginal neighborhood query blocks do not align")
        marginal = 2 * np.minimum(alpha, beta) if weaker else alpha + beta
        yield original[rows], linked, marginal


def _combine_paired_neighborhood(linked, marginal):
    import numpy as np

    both = np.isfinite(linked) & np.isfinite(marginal)
    score = np.maximum(linked, marginal)
    score[both] = (2 / 3) * linked[both] + marginal[both] / 3
    return score


def _paired_neighborhood_blocks(queries, catalogues, context, *, arm, threads, exclude_exact,
                                distance_options=None, target_indices=None, reference_balanced=False,
                                calibrations=None):
    for rows, linked, marginal in _paired_neighborhood_components(
        queries, catalogues, context, arm=arm, threads=threads, exclude_exact=exclude_exact,
        distance_options=distance_options, target_indices=target_indices, weaker=reference_balanced,
        calibrations=calibrations,
    ):
        combined = _combine_paired_neighborhood(linked, marginal)
        if reference_balanced:
            import numpy as np
            from ..evalue.reference_balance import median_offset

            contribution = np.where(np.isfinite(marginal), marginal, 0)
            contribution = np.where(np.isfinite(linked), contribution / 3, contribution)
            yield rows, combined, median_offset(combined, contribution)
        else:
            yield rows, combined


def _competitive_scores(native, hits, members, starts, membership_groups, backgrounds, *,
                        locus, source_adjustment, shortlist=None, ranks=1):
    """Evaluate every target whose upper bound can still reach the requested rank."""
    import numpy as np
    from ..evalue.competitive import MAX_MIDPOINT_GAP_PER_CHAIN, reduced_hits

    rule = RULES[locus]
    chain_count = len(CHAINS[locus])
    target_hits = hits[:, members]
    if source_adjustment is not None:
        target_hits -= source_adjustment
    first = np.minimum.reduceat(target_hits, starts, axis=1)
    columns = np.arange(len(members))
    earliest = np.minimum.reduceat(np.where(target_hits == first[:, membership_groups], columns, len(columns)),
                                   starts, axis=1)
    target_hits[np.arange(len(hits))[:, None], earliest] = np.inf
    second = np.minimum.reduceat(target_hits, starts, axis=1)
    second = np.where(np.isfinite(second), second, first)

    def score(rows, column):
        background = backgrounds[column]
        competitor = _shortlisted_competitor(native, rows, background, rule["background_rank"], shortlist)
        return reduced_hits(first[rows, column], second[rows, column], competitor, rule, chain_count)

    # Include the most the positive second-hit term can contribute.
    # A target can still tie if its upper bound equals the incumbent.
    upper = -first + max(rule["second_hit_gap_weight"], 0) * (MAX_MIDPOINT_GAP_PER_CHAIN * chain_count)
    if ranks == 2 and upper.shape[1] >= 2:
        seeds = np.argpartition(upper, -2, axis=1)[:, -2:]
    else:
        seeds = upper.argmax(axis=1)[:, None]
    values = np.full(first.shape, -np.inf)
    for column in np.unique(seeds):
        rows = np.flatnonzero((seeds == column).any(axis=1) & np.isfinite(first[:, column]))
        values[rows, column] = score(rows, column)
    bound = np.take_along_axis(values, seeds, axis=1).min(axis=1)
    possible = np.isfinite(first) & (upper >= bound[:, None])
    possible[np.arange(len(hits))[:, None], seeds] = False
    for column in np.flatnonzero(possible.any(axis=0)):
        rows = np.flatnonzero(possible[:, column])
        values[rows, column] = score(rows, column)
    return values, upper, first


def _competitive_winners(native, hits, members, starts, membership_groups, backgrounds, *,
                         locus="paired", source_adjustment=None, literal_labels=None, literal_keys=None,
                         shortlist=None, runner_up=None):
    import numpy as np

    values, upper, first = _competitive_scores(
        native, hits, members, starts, membership_groups, backgrounds,
        locus=locus, source_adjustment=source_adjustment, shortlist=shortlist,
        ranks=2 if runner_up is not None else 1,
    )
    maximum, winners, tied = _winning_scores(values)
    if runner_up is not None and values.shape[1] > 1:
        runner_up[:] = np.partition(values, -2, axis=1)[:, -2]
    literal = None
    if literal_keys is not None:
        literal = np.full(len(hits), -1, dtype=np.intp)
        for row in np.flatnonzero(tied):
            top = np.flatnonzero(values[row] == maximum[row])
            order = top[np.argsort(-upper[row, top], kind="stable")]
            resolved = _most_specific(order, literal_labels)
            if resolved is not None and np.any(hits[row, literal_keys[resolved]] == first[row, resolved]):
                literal[row] = resolved
    return maximum, winners, tied, literal


def _most_specific(order, labels):
    """Choose the unique normalized pMHC that refines every tied label."""
    candidates = {}
    for index in order:
        candidates.setdefault(labels[index], index)
    qualified = [index for (peptide, a, b, cls), index in candidates.items() if all(
        peptide == other_peptide and cls == other_class
        and (a == other_a or a.startswith(other_a + ":"))
        and (b == other_b or b.startswith(other_b + ":"))
        for other_peptide, other_a, other_b, other_class in candidates
    )]
    return qualified[0] if len(qualified) == 1 else None


def _winner_maxima(queries, fixed, groups, backgrounds, context, labels, null_source, *, threads, exclude_exact,
               locus="paired", sources=None, literal_keys=None, with_runner_up=False,
               distance_options=None):
    """Retain complete-query maxima without keeping a query-by-target table.

    ``distance_options`` is the run's declared scoring rule and must reach the distance
    the same way it reaches the neighbourhood path. Dropping it here silently scored every
    ``--maxima-only`` run with the built-in clipped geometry whatever rule the caller
    named; it only became visible once 1.5.0 made the default rule a different table from
    the one the precomputed V loops are built against.
    """
    import numpy as np

    from json import loads

    maximum = np.full(queries.height, -np.inf)
    winners = np.zeros(queries.height, dtype=np.intp)
    tied = np.zeros(queries.height, dtype=bool)
    runner_up = np.full(queries.height, -np.inf) if with_runner_up else None
    literal = None
    literal_labels = None
    if literal_keys is not None:
        literal = np.full(queries.height, -1, dtype=np.intp)
        literal_labels = [(p, a.strip().upper().removeprefix("HLA-"), b.strip().upper().removeprefix("HLA-"), c)
                          for p, a, b, c in map(loads, labels)]
    if groups:
        sizes = np.fromiter(map(len, groups), dtype=np.intp)
        members = np.concatenate(groups)
        starts = np.r_[0, sizes.cumsum()[:-1]]
        membership_groups = np.repeat(np.arange(len(groups)), sizes)
        adjustment = None if sources is None else RULES[locus]["source_bonus"] * np.concatenate(sources)
        for rows, native, hits in _distance_blocks(queries, fixed, context, threads=threads,
                                                   exclude_exact=exclude_exact,
                                                   columns=max(fixed.height, len(members)), locus=locus,
                                                   **(distance_options or {})):
            second = np.full(len(rows), -np.inf) if with_runner_up else None
            maximum[rows], winners[rows], tied[rows], resolved = _competitive_winners(
                native, hits, members, starts, membership_groups, backgrounds,
                locus=locus, source_adjustment=adjustment, literal_labels=literal_labels,
                literal_keys=literal_keys, shortlist=_native_shortlist(native), runner_up=second)
            if runner_up is not None:
                runner_up[rows] = second
            if literal is not None:
                literal[rows] = resolved
    table = _call_table(queries["query_id"], maximum, winners, tied, labels, null_source, literal)
    if runner_up is not None:
        import polars as pl

        table = table.with_columns(pl.Series("runner_up", np.where(np.isfinite(runner_up), runner_up, np.nan))
                                   .fill_nan(None))
    return table


def _winning_scores(base):
    import numpy as np

    maximum = base.max(axis=1, initial=-np.inf)
    tied = np.isfinite(maximum) & (np.count_nonzero(base == maximum[:, None], axis=1) > 1)
    winners = base.argmax(axis=1) if base.shape[1] else None
    return maximum, winners, tied


def _maxima_table(query_ids, base, labels, null_source):
    return _call_table(query_ids, *_winning_scores(base), labels, null_source)


def _call_table(query_ids, maximum, winners, tied, labels, null_source, literal=None):
    import numpy as np
    import polars as pl

    finite = np.isfinite(maximum)
    labels = np.asarray(labels, dtype=object)
    supported = finite & ~tied
    if literal is not None:
        rescued = (literal >= 0) & (maximum >= LITERAL_MIN_SCORE)
        supported |= rescued
        winners = np.where(rescued, literal, winners)
    target = labels[winners] if len(labels) else None
    table = pl.DataFrame({
        "query_id": query_ids,
        "target": pl.Series(np.where(supported, target, None).tolist(), dtype=pl.String),
        "maximum": pl.Series(np.where(finite, maximum, np.nan)).fill_nan(None),
        "score": pl.Series(np.where(supported, maximum, np.nan)).fill_nan(None),
        "tied": tied,
    })
    if literal is not None:
        candidates = labels[literal] if len(labels) else None
        table = table.with_columns(
            pl.Series("literal_target", np.where(literal >= 0, candidates, None).tolist(), dtype=pl.String),
            pl.Series("tie_resolved", rescued))
    if null_source is not None:
        table = table.with_columns(pl.lit("null").alias("outcome"),
                                   pl.lit(null_source).alias("null_source"))
    return table


def _target_axis(targets):
    import json
    import polars as pl

    labels = [json.dumps(target, separators=(",", ":")) for target in targets.iter_rows()]
    return pl.DataFrame({"target": pl.Series(labels, dtype=pl.String), "mhc_class": targets["mhc_class"]})


def _score_binding(reference_keys, exclude_exact, *, context, species="mouse", locus="paired",
                   reference_population="curated-benchmark", tie_policy="abstain",
                   distance_options=None, calibration_sha256=None):
    from hashlib import sha256 as digest
    from importlib.metadata import version
    from importlib.resources import files
    from ..db.cache import sha256

    # Compare resolved scoring inputs. A file path alone would change across machines
    # and a table name alone would survive a change to the actual residue costs.
    options = distance_options or {}
    matrix = context["matrix"]
    geometry = {
        "matrix": "custom" if isinstance(matrix, Path) else matrix,
        "costs_sha256": digest(context["costs"].astype("<i4", copy=False).tobytes()).hexdigest(),
        "v_regions": context["v_regions"],
        "mhc_class": context["mhc_class"],
        "distance": options.get("scoring_geometry", "native"),
        "position_weighting": options.get("position_weighting", "uniform"),
        "interface_weight": options.get("interface_weight", 0.0),
        "maximum_substitution_cost": context["distance_units"][0],
        "calibration_sha256": calibration_sha256,
    }

    return {
        "species": species, "locus": locus, "reference_population": reference_population,
        "tie_policy": tie_policy,
        "literal_tie_min_score": LITERAL_MIN_SCORE if tie_policy == "literal" else None,
        "exact_hits_excluded": exclude_exact, "reference_keys": reference_keys,
        "score_geometry": geometry,
        "software": {package: version(package) for package in ("vdjmatch", "seqtree", "vdjtools")},
        "v_loop_model_sha256": sha256(Path(str(files("vdjmatch.resources") / "vloops" / f"{species}_v_loops.tsv"))),
        "source_sha256": sha256(Path(__file__)),
        "region_weights": REGION_WEIGHTS, "competitive_rule": RULES[locus],
    }


def main(args):
    import json

    import numpy as np
    import polars as pl
    from .equal_tail import _queries
    from .. import db
    from ..db.cache import sha256
    from ..evalue.equal_tail import _prepare
    from ..match.geometry import precompute_v_loop_distances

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
    with_runner_up = getattr(args, "with_runner_up", False)
    tie_policy = getattr(args, "tie_policy", "abstain")
    neighborhood = getattr(args, "neighborhood", None)
    distance_rule = getattr(args, "neighborhood_distance", None)
    cost_table = getattr(args, "neighborhood_cost_table", None)
    search_targets = getattr(args, "search_targets", None)
    if distance_rule and not neighborhood:
        raise ValueError("--neighborhood-distance requires a neighborhood replay")
    if cost_table is not None and (not neighborhood or distance_rule not in (None, "native")):
        raise ValueError("--neighborhood-cost-table requires native neighborhood geometry")
    if search_targets is not None and not neighborhood:
        raise ValueError("--search-targets requires a neighborhood replay")
    reference_balanced = getattr(args, "reference_balanced", False)
    if reference_balanced and (species != "human" or neighborhood != "inverse-rank" or
                               distance_rule not in (None, "native") or cost_table is None):
        raise ValueError("--reference-balanced requires human inverse-rank with an explicit native cost table")
    if getattr(args, "calibrated_distance", False):
        import warnings

        if not neighborhood or not neighborhood.startswith("inverse-rank"):
            raise ValueError("--calibrated-distance requires an inverse-rank neighborhood")
        warnings.warn("Replaying historical C1: reference pair distances and query neighborhood means "
                      "can differ in units, weighting and membership. See the calibrated-distance CLI notes.",
                      UserWarning)
    paired_marginals = getattr(args, "paired_marginals", False) or (reference_balanced and locus == "paired")
    if paired_marginals and (not neighborhood or locus != "paired"):
        raise ValueError("--paired-marginals requires a paired neighborhood replay")
    source_exact = getattr(args, "exclude_source_exact", None)
    if source_exact is not None and (not neighborhood or locus == "paired" or args.exclude_exact
                                     or not source_exact.strip()):
        raise ValueError("--exclude-source-exact requires a single-chain neighborhood replay and one reference ID")
    if neighborhood and (with_runner_up or tie_policy != "abstain" or args.withhold_peptides is not None):
        raise ValueError("--neighborhood requires ordinary abstaining winner selection without runner-up export")
    if with_runner_up and not maxima_only:
        raise ValueError("--with-runner-up requires --maxima-only")
    if tie_policy == "literal" and (locus != "paired" or not maxima_only):
        raise ValueError("literal tie resolution requires paired --maxima-only scoring")
    if args.withhold_peptides is not None and (maxima_only or locus != "paired"):
        raise ValueError("peptide withholding requires the full paired target matrix")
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
    if args.withhold_peptides is not None:
        inputs["withhold_peptides"] = args.withhold_peptides
        if null_source is None:
            null_source = "withheld"
    digests = {name: sha256(path) for name, path in inputs.items()}
    regions = getattr(args, "score_regions", None) or ("cdr12" if neighborhood else "cdr12plus")
    score_matrix = getattr(args, "score_matrix", None)
    if cost_table is not None and score_matrix is not None:
        raise ValueError("--neighborhood-cost-table and --score-matrix both set the table")
    if cost_table is None and hasattr(args, "score_matrix"):
        # The parser leaves the matrix unset so a named table can still be told from an
        # unnamed one; an unnamed one is the benchmarked rule, which 1.5.0 ships as the
        # default so an ordinary annotation and a benchmark lane compare receptors alike.
        # A caller that never declared a rule at all -- a hand-built namespace from inside
        # the package, which is how the paired ranking verb reaches this -- carries no
        # `score_matrix` attribute and keeps the geometry it asked for.
        score_matrix = score_matrix or DEFAULT_RULE["matrix"]
    # `rearrangement` names the model of the receptors being compared rather than a fixed
    # table, so it resolves here, against this run's species and locus. A paired run has
    # two models and one context, so it raises rather than scoring both chains with one
    # chain's prior; resolve_matrix says so.
    score_matrix = resolve_matrix(score_matrix, species, locus)
    table = cost_table if cost_table is not None else score_matrix
    context = precompute_v_loop_distances(species=species, v_regions=regions,
                                          mhc_class=getattr(args, "score_mhc_class", None),
                                          **({"matrix": table} if table is not None else {}))
    weighting = getattr(args, "score_position_weighting", "uniform")
    if weighting == "auto" and (distance_rule or "native") != "native":
        # `auto` means "shape the junction where it applies". A substituted geometry --
        # Hamming, Levenshtein, the edit bridge -- carries no per-position weights, so
        # that is a place it does not apply, and the default must resolve there rather
        # than refuse. Naming `ndn` outright against such a geometry still raises.
        weighting = "uniform"
    distance_options = {"scoring_geometry": distance_rule or "native",
                        "position_weighting": weighting,
                        "interface_weight": getattr(args, "score_interface_weight", 0.0)}
    if table is not None:
        # Whatever the table, distances reach the reducer in the deployed unit, so the
        # margins and caps published against it keep their meaning.
        distance_options["cost_table_scale"] = context["distance_units"][0] / 4
    if distance_rule == "affine-cdr3":
        from ..match.alignment import native_affine_cdr3_options

        distance_options["affine_options"] = native_affine_cdr3_options(2 * context["distance_units"][0])
    organism = {"human": "HomoSapiens", "mouse": "MusMusculus"}[species]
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
        catalogue_spelling = {"human": "HomoSapiens", "mouse": "MusMusculus"}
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
        fixed, targets, groups, backgrounds, sources, literal_keys = catalogues["paired"]
    elif reference_balanced:
        reference_rows, reference_keys = _reference_keys(raw, context["model"], locus)
        fixed, targets, groups, backgrounds, sources, literal_keys = _catalogue(
            reference_rows, reference_keys, species=species, locus=locus)
    else:
        fixed, targets, groups, backgrounds, sources, literal_keys = _reference_catalogue(
            raw, context["model"], species=species, locus=locus,
            background_memberships=args.withhold_peptides is not None, literal_ties=tie_policy == "literal")
    queries, ingestion = _queries(args.queries, locus, species, declared=False)
    if queries.is_empty() or queries.height * len(chains) != ingestion["output_rows"] or not queries.select(pl.all_horizontal(
        pl.col("cdr3" + chain).str.contains(r"^[ACDEFGHIKLMNPQRSTVWY]+$").fill_null(False) for chain in chains
    ).all()).item():
        raise ValueError(f"provide complete {species} {locus} queries with canonical junctions")
    queries = _prepare(queries, chains, context["model"])
    folds = None
    base = None
    target_indices = None if search_targets is None else _search_target_indices(search_targets, targets)
    target_axis = _target_axis(targets if target_indices is None else targets[target_indices])
    labels = target_axis["target"].to_list()
    from ..evalue.neighborhood import paths_taken, reset_paths_taken

    # The 1.3.2/1.3.3 fast paths are gated on properties of the run, so the
    # receipt must say which route this search actually took.
    reset_paths_taken()
    calibration_report = None
    source_masks = None
    if paired_marginals:
        calibrations = None
        if getattr(args, "calibrated_distance", False):
            calibrations = {
                lane: _catalogue_calibration(
                    lane_fixed, lane_groups, list(lane_targets["epitope"]), context, locus=lane,
                    threads=args.threads,
                    cost_table_scale=distance_options.get("cost_table_scale"))
                for lane, (lane_fixed, lane_targets, lane_groups, *_) in catalogues.items()
            }
            calibration_report = calibrations
        blocks = _paired_neighborhood_blocks(queries, catalogues, context, arm=neighborhood,
                                             threads=args.threads, exclude_exact=args.exclude_exact,
                                             distance_options=distance_options, target_indices=target_indices,
                                             reference_balanced=reference_balanced,
                                             calibrations=calibrations)
        base, maxima = _collect_neighborhood(queries, blocks, labels, null_source, maxima_only=maxima_only)
    elif neighborhood:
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

        calibration = None
        if getattr(args, "calibrated_distance", False):
            # The whole catalogue, not the searched subset: a restricted run still looks
            # its target's curve up by name, and a curve must not depend on the subset.
            calibration = _catalogue_calibration(
                fixed, groups, list(targets["epitope"]), context, locus=locus,
                threads=args.threads,
                cost_table_scale=distance_options.get("cost_table_scale"))
            calibration_report = {locus: calibration}
        blocks = _neighborhood_blocks(
            queries, fixed, targets, groups, backgrounds, context, arm=neighborhood,
            calibration=calibration,
            threads=args.threads, exclude_exact=args.exclude_exact, locus=locus,
            columns=max(fixed.height, len(groups)), source_masks=source_masks,
            distance_options=distance_options, target_indices=target_indices, pool_weights=pool_weights,
            parallel_reduction=reference_balanced,
        )
        if reference_balanced:
            blocks = ((rows, scores, median_offset(scores)) for rows, scores in blocks)
        base, maxima = _collect_neighborhood(queries, blocks, labels, null_source, maxima_only=maxima_only)
    elif maxima_only:
        maxima = _winner_maxima(queries, fixed, groups, backgrounds, context, labels, null_source,
                            threads=args.threads, exclude_exact=args.exclude_exact, locus=locus, sources=sources,
                            literal_keys=literal_keys, with_runner_up=with_runner_up,
                            distance_options=distance_options)
    elif args.withhold_peptides is None:
        base = _base_scores(queries, fixed, groups, backgrounds, context,
                            threads=args.threads, exclude_exact=args.exclude_exact, locus=locus, sources=sources,
                            distance_options=distance_options)
    else:
        folds = _withholding_folds(args.withhold_peptides, queries["query_id"],
                                   set(raw["epitope"].drop_nulls()) - {""})
        base = _withheld_scores(queries, fixed, targets, groups, backgrounds, context,
                                folds=folds, threads=args.threads, exclude_exact=args.exclude_exact,
                                distance_options=distance_options)
    if base is not None and not neighborhood:
        maxima = _maxima_table(queries["query_id"], base, labels, null_source)
    if digests != {name: sha256(path) for name, path in inputs.items()}:
        raise ValueError("score inputs changed during replay")
    out.mkdir(parents=True, exist_ok=False)
    if calibration_report is not None:
        _write_calibration_report(calibration_report, out)
    if base is not None:
        np.savez(out / "base.npz", base=base)
    junctions = [pl.col("cdr3" + c).alias(JUNCTION_COLUMNS[c]) for c in chains]
    # The queries' resolved V alleles travel with their junctions for the same reason the
    # references' do: a matched rival comparison is run from these files and nothing else.
    query_genes = [pl.col("native" + c).alias(V_CALL_COLUMNS[c]) for c in chains]
    queries.select("query_id", *junctions, *query_genes).write_csv(
        out / "queries.tsv", separator="\t")
    target_axis.write_csv(out / "targets.tsv", separator="\t")
    if folds is None:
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
        fold_status = {"motif_reference_keys": member_rows["reference_key"].n_unique()}
    else:
        fold_status = {"withholding_folds": len(folds)}
    if (neighborhood == "inverse-rank" and not reference_balanced and not paired_marginals
            and not getattr(args, "calibrated_distance", False)):
        from ..evalue import relative_support
        maxima = maxima.with_columns(
            pl.Series("relative_support", relative_support(maxima["score"].to_numpy())).fill_nan(None))
    maxima.write_csv(out / "maxima.tsv", separator="\t")
    binding = _score_binding(fixed.height, args.exclude_exact, context=context, species=species, locus=locus,
                             distance_options=distance_options,
                             calibration_sha256=sha256(out / "calibration.tsv") if calibration_report is not None else None,
                             reference_population=reference_population, tie_policy=tie_policy)
    if neighborhood:
        from seqtree import _core
        from ..evalue import neighborhood as reducer
        from ..match import geometry

        binding.update(
            region_weights={"cdr1": 1, "cdr2": 1, "cdr25": 0, "cdr3": 3},
            competitive_rule={"neighborhood": neighborhood, "distance_unit": 1, "junction_trim": [3, 2]},
            score_sources_sha256={module.__name__: sha256(Path(module.__file__))
                                  for module in (reducer, geometry, _core)},
        )
        if calibration_report is not None:
            binding["competitive_rule"]["distance_lookup"] = "historical-C1"
        if source_exact is not None:
            binding["competitive_rule"]["exact_only_source"] = source_exact
        if search_targets is not None:
            binding["competitive_rule"]["target_scope"] = "explicit-pmhc"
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
                binding["region_weights"] = {}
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
    (out / "manifest.json").write_text(json.dumps({
        "inputs_sha256": digests, **binding,
        "reduction_paths": paths_taken(),
        "queries": queries.height, "targets": target_axis.height,
        "supported_queries": maxima["maximum"].count(),
        "unique_winners": maxima.filter(~pl.col("tied"))["score"].count(),
        "callable_queries": maxima["score"].count(),
        "top_ties": int(maxima["tied"].sum()), "null_source": null_source,
        **fold_status, "maxima_only": maxima_only,
        "threads": args.threads,
        "outputs_sha256": {file.name: sha256(file) for file in sorted(out.iterdir())},
    }, indent=2) + "\n")
    return 0


def _all_valid(raw):
    import polars as pl

    return raw.with_columns(
        pl.col("cdr3").str.contains(r"^[ACDEFGHIKLMNPQRSTVWY]+$").fill_null(False).alias("reference_valid"))
