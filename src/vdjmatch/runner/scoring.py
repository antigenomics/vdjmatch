"""Score fixed receptor catalogues and bind score populations to their producer."""
from pathlib import Path

from ..config import (BACKGROUND_SEED, DEFAULT_NEIGHBORHOOD, DEFAULT_RULE, MAX_BACKGROUND_PROBES,
                      MIN_BACKGROUND_PROBES, MIN_TAIL_SAMPLES, V_REGION_COPIES, resolve_matrix)

# V-loop correction used by fixed rectangles without measured contact weights,
# including mock-panel replays.
REGION_WEIGHTS = {"cdr1": 1 + 1 / 256, "cdr2": 3 / 4 + 1 / 256, "cdr25": 3 / 2 + 1 / 256}
CHAINS = {"paired": "ab", "TRA": "a", "TRB": "b"}


def _reference_keys(raw, model, locus):
    import polars as pl
    from ..evalue.v_alleles import _eligible, _prepare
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
                         allow_empty=False, target_filter=None, declared_axis=None, source_counts=True):
    rows, fixed = _reference_keys(raw, model, locus)
    return _catalogue(rows, fixed, species=species, locus=locus, background_memberships=background_memberships,
                      allow_empty=allow_empty, target_filter=target_filter,
                      declared_axis=declared_axis, source_counts=source_counts)


def _catalogue(rows, fixed, *, species, locus, background_memberships=False,
               allow_empty=False, target_filter=None, declared_axis=None, source_counts=True):
    import numpy as np
    import polars as pl
    from ..aggregate.assayed_targets import assayed_targets
    from ..aggregate.candidates import PMHC
    from ..evalue.reference_balance import restriction_pools

    if declared_axis is None:
        declared_axis = _declared_targets(rows)
    declared = declared_axis.with_row_index("query_id").with_columns(pl.lit(species).alias("species"))
    if target_filter is not None:
        declared = declared.filter(target_filter)
    if declared.is_empty() and not allow_empty:
        raise ValueError(f"{species} reference has no eligible {locus} pMHC targets")
    restrictions = ["mhc_a", "mhc_b", "mhc_class"]
    pools = restriction_pools(rows, declared.select(restrictions).unique())
    groups, backgrounds = [], []
    # The pools a target's background is drawn from, so that a caller scoring several
    # targets against the same restriction can scan that pool once instead of once each.
    pool_order = {triple: index for index, triple in enumerate(pools)}
    pool_keys = [pools[triple][3] for triple in pool_order]
    pool_of, dropped_positions = [], []
    nothing = np.empty(0, dtype=np.uint32)
    sources = [] if source_counts and locus == "TRB" else None
    for target, _, selected in assayed_targets(declared.select("query_id"), declared, rows, species):
        if sources is None:
            members = selected["reference_key"].unique().sort().to_numpy()
        else:
            counts = selected.group_by("reference_key").agg(
                pl.col("reference_id").drop_nulls().n_unique().alias("sources")).sort("reference_key")
            members = counts["reference_key"].to_numpy()
            sources.append(np.log2(np.maximum(1, counts["sources"].to_numpy())))
        triple = tuple(target[field] for field in restrictions)
        keys, epitopes, epitope_codes, unique_keys, sole, code_of, dropped = pools[triple]
        # An epitope the pool does not carry excludes nothing, and -1 marks a key that
        # carries more than one epitope, so the absent code has to miss both.
        excluded = code_of.get(target["epitope"], -2)
        groups.append(members)
        pool_of.append(pool_order[triple])
        dropped_positions.append(dropped.get(excluded, nothing))
        if background_memberships:
            kept = epitope_codes != excluded
            backgrounds.append((keys[kept], epitopes[kept]))
        else:
            backgrounds.append(unique_keys[sole != excluded])
    shared = None if background_memberships else (pool_keys, pool_of, dropped_positions)
    return fixed, declared.select(PMHC), groups, backgrounds, sources, shared
def _regional_corrections(context, locus):
    """Adjust a comparator's V-loop distances for the fixed-target rectangle.

    The rectangle uses per-loop coefficients or, for a unit-weighted comparator,
    the difference introduced by measured contact weights. Ordinary catalogue
    searches use the selected native V-region table directly.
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
        if region == "cdr25" and not V_REGION_COPIES[context["v_regions"]][1]:
            continue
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


def _prior_penalties(table, species, locus):
    """The base substitution table the junction prior rescales, over the twenty residues."""
    if table in (None, "vdjam"):
        return None
    from ..match.geometry import REARRANGEMENT_PREFIX
    if table != "rearrangement" and not (isinstance(table, str) and table.startswith(REARRANGEMENT_PREFIX)):
        raise ValueError("--junction-prior scales the vdjam or the rearrangement table")
    from vdjtools.model import load_bundled
    from ..match.rearrangement import RESOLVED_SCALE, cost_table
    return cost_table(load_bundled(locus, organism=species), scale=RESOLVED_SCALE).astype(float)


def _endpoint_penalties(prior, junctions):
    """Pack canonical endpoint rows for the native codec after the benchmark junction trim."""
    import numpy as np
    from seqtree import amino_acids
    from ..match.scoring import STANDARD_RESIDUES

    order = amino_acids()
    columns = [order.index(aa) for aa in STANDARD_RESIDUES]
    n = sum(max(0, len(seq) - 5) for seq in junctions)
    packed = np.zeros((n, len(order)), dtype=np.float64)
    offset = 0
    # Limit temporary float rows; the full reference array is reused for every query block.
    for start in range(0, len(junctions), 4096):
        rows = prior.endpoint_rows_batch(junctions[start:start + 4096])
        core = np.concatenate([r[3:-2] for r in rows])
        if not np.isfinite(core).all() or core.min(initial=0) < 0:
            raise ValueError("invalid junction endpoint cost")
        packed[offset:offset + len(core), columns] = core
        offset += len(core)
    return packed


def _distance_blocks(queries, fixed, context, *, threads, exclude_exact, columns, locus, native_only=False,
                     scoring_geometry="native", affine_options=None, cost_table_scale=None,
                     position_weighting="uniform", interface_weight=0.0):
    """Query-by-reference distance blocks, under the run's declared scoring rule.

    ``position_weighting`` and ``interface_weight`` are the same two terms the
    fixed-rectangle path takes, resolved by the same :mod:`vdjmatch.match.score_rule`, so
    the ordinary search scores what a matched comparison scores.
    """
    import numpy as np
    from ..evalue.v_alleles import _eligible
    from ..match.geometry import distance_matrix, paired_distance_matrix, static_endpoint_rows
    from ..match.geometry import _trimmed_weight_rows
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
    tables = [] if native_only or context.get("contact_partner") else [
        _regional_corrections(context, "TRA" if chain == "a" else "TRB") for chain in chains
    ]
    refs = [fixed["cdr3" + chain].to_list() for chain in chains]
    ref_alleles = [fixed["native" + chain].to_list() for chain in chains]
    # The reference side does not change between blocks, so its profiles are built once.
    reference_profiles = [profiles_or_flat(shaped[c], refs[c], ref_alleles[c], loci[c])
                          for c in range(len(chains))]
    priors = context.get("junction_priors")
    continuous = context.get("costs") is not None and context["costs"].dtype.kind == "f"
    # The reference weights follow from the reference profiles and the trim, and a search
    # runs one reference set against many query blocks, so trimming them per block
    # repeated the whole reference side once per block. On a human TRB catalogue that was
    # the largest single per-query cost in the search.
    ctrim = native_options.get("ctrim", 2)
    reference_weights = [_trimmed_weight_rows(refs[c], reference_profiles[c], ctrim,
                                              continuous=continuous or priors is not None)
                         for c in range(len(chains))] if any(shaped) else None
    ref_costs = None
    if priors:
        ref_costs = [_endpoint_penalties(priors[lane], refs[c]) for c, lane in enumerate(loci)]
    elif continuous:
        ref_costs = [static_endpoint_rows(chain_refs, context["costs"]) for chain_refs in refs]
    if cost_table_scale is not None and not continuous and not eligible.is_empty():
        bound = 0
        for chain, sequences in zip(chains, refs, strict=True):
            longest = max(max(map(len, sequences)), eligible["cdr3" + chain].str.len_chars().max())
            locus_table = context["tables"]["TRA" if chain == "a" else "TRB"][1]
            bound += 3 * context["distance_units"][0] * longest + int(locus_table.max())
        if bound > np.iinfo(np.int32).max:
            raise ValueError("cost table and junction lengths exceed the native integer distance range")
    exact_codes = [_junction_codes(chain_refs) for chain_refs in refs] if exclude_exact else None
    ri = [] if not tables else [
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
                reference=reference_profiles, reference_weights=reference_weights)
            if ref_costs is not None:
                names = ["endpoint_costs"] if len(chains) == 1 else ["endpoint_costs_alpha", "endpoint_costs_beta"]
                for c, name in enumerate(names):
                    query_costs = _endpoint_penalties(priors[loci[c]], sequences[c]) if priors else None
                    extras[name] = (query_costs, ref_costs[c])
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
        correction = 0.0
        for i, (axis, table) in enumerate(tables):
            correction = correction + table[np.ix_(np.searchsorted(axis, alleles[i]), ri[i])]
        yield part["_i"].to_numpy(), native, native + correction


def _source_exact_masks(raw, model, fixed, targets, groups, backgrounds, *, species, locus, source):
    """Compare membership provenance on the fixed target axis."""
    import numpy as np
    import polars as pl

    from_source = pl.col("reference_id").eq(source).fill_null(False)
    if raw.filter(from_source & (pl.col("gene") == locus)).is_empty():
        raise ValueError("source-exact mask requires a matching reference source in the selected locus")
    independent, _, members, controls, _, _ = _reference_catalogue(
        raw.filter(~from_source), model, species=species, locus=locus, declared_axis=targets, source_counts=False,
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
    from ..io.airr import read_table

    frame = read_table(path)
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


def _background_probes(reference, largest):
    """Background receptors to probe, from the smallest quantile the budget will read.

    The deepest the order statistic reaches is ``1 / (N + 1)`` for the largest target, so
    the sample has to be big enough that this quantile rests on ``MIN_TAIL_SAMPLES``
    observations. One probe contributes ``reference`` distances, which fixes the count.
    """
    if reference < 1:
        return 0
    needed = -(-MIN_TAIL_SAMPLES * (largest + 1) // reference)
    return int(min(max(needed, MIN_BACKGROUND_PROBES), MAX_BACKGROUND_PROBES, reference))


def _background_distances(fixed, context, *, locus, threads, distance_options=None,
                          sample=None, seed=BACKGROUND_SEED):
    """A sample of the lane's background receptor-to-reference distances.

    The order-statistic centring needs to know where the ``i``-th nearest of ``N``
    references lands by chance, which is a property of the reference population's own
    distance distribution. Measuring it on a fixed sample of the reference against the
    whole reference keeps it independent of the query set and of every label, and costs
    one batched native search. Self-distances are dropped: a receptor's distance to
    itself is not a background distance.
    """
    import numpy as np

    if fixed.is_empty():
        return np.zeros(0)
    rows = min(sample or fixed.height, fixed.height)
    index = np.sort(np.random.default_rng(seed).choice(fixed.height, rows, replace=False))
    probe = fixed[index]
    # The same distance options the search itself runs under, so the sample lands in the
    # unit the reducer sees. Dropping the table scale here would measure native units
    # against deployed ones and shift every target by a factor of the matrix scale.
    collected = []
    for taken, native, _ in _distance_blocks(probe, fixed, context, threads=threads,
                                             exclude_exact=False, columns=fixed.height,
                                             locus=locus, native_only=True,
                                             **(distance_options or {})):
        block = np.array(native, dtype=float, copy=True)
        block[np.arange(len(taken)), index[taken]] = np.inf
        collected.append(block[np.isfinite(block)])
    if not collected:
        return np.zeros(0)
    return np.concatenate(collected)


def _finish_scores(scores, panel_bits, rows, standardise=None, prior=None):
    """Standardise each target's column, add its prior and the panel evidence, in place."""
    import numpy as np

    if standardise is not None:
        for column, (offset, scale) in enumerate(standardise):
            column_scores = scores[:, column]
            finite = np.isfinite(column_scores)
            column_scores[finite] = (column_scores[finite] + offset) / scale
    for addend in (prior, None if panel_bits is None else panel_bits[rows]):
        if addend is not None:
            finite = np.isfinite(scores)
            scores[finite] = (scores + addend)[finite]
    return scores


def _panel_channel(frame, chain):
    """The chain's junctions and its V identity as the geometry resolved it.

    The V allele name is used where the prepared frame carries it; otherwise the
    resolved native V geometry, which is the same identity in the form the search uses.
    """
    import polars as pl

    junctions = frame["cdr3" + chain].fill_null("").to_list()
    column = next((c for c in ("allele" + chain, "native" + chain) if c in frame.columns), None)
    if column is None:
        return junctions, None
    series = frame[column]
    if series.dtype != pl.Utf8:
        series = pl.Series([None if v is None else str(v) for v in series.to_list()])
    return junctions, series.fill_null("").to_list()


def _panel_bits(queries, fixed, groups, locus):
    """One-versus-many reference evidence in bits, summed over chains and channels.

    The declared panel is what the targets are, so the statistic is each target's
    reference composition against the rest of the declared panel's. The same reference
    profiles score all queries, including those with exact reference hits.
    """
    import numpy as np

    from ..evalue.panel_evidence import panel_evidence

    total = np.zeros((queries.height, len(groups)))
    for chain in CHAINS[locus]:
        reference, reference_values = _panel_channel(fixed, chain)
        query, query_values = _panel_channel(queries, chain)
        total += panel_evidence(query, reference, groups,
                                query_values=query_values, reference_values=reference_values)
    return total


def resolve_scoring_rule(*, species, locus, chains, regions=None, matrix=None,
                         weighting=None, mhc_class=None,
                         interface_weight=0.0, junction_prior=None, cost_table=None,
                         neighborhood=True, distance_rule=None):
    """The deployed rule's geometry and distance options, for every entry point.

    One implementation, because ``score`` and ordinary ``annotate`` must compare receptors
    alike: a user whose annotation disagrees with the benchmark that justified it has been
    sold a different method. Four things have to travel together and each of them moves the
    number -- the substitution table, the germline regions, the position weighting, and the
    division that puts the distance in the deployed unit where one maximal substitution is
    4. Separating them is how ordinary annotation came to score a demo pair at -976 while
    the benchmarked rule scored it at -0.017: the same table read in native cost units,
    added to an enrichment in bits with a coefficient of one, so the enrichment term the
    method contributes was numerically invisible.

    Returns the geometry context, the distance options the reducer takes, the resolved
    matrix name and the table the manifest records.
    """
    from ..match.geometry import precompute_v_loop_distances

    regions = regions or DEFAULT_RULE["regions"]
    weighting = weighting or DEFAULT_RULE["weighting"]
    if cost_table is not None and matrix is not None:
        raise ValueError("--neighborhood-cost-table and --score-matrix both set the table")
    if cost_table is None:
        # The parser leaves the matrix unset so a named table can still be told from an
        # unnamed one; an unnamed one is the benchmarked rule, which 1.5.0 ships as the
        # default so an ordinary annotation and a benchmark lane compare receptors alike.
        matrix = matrix or DEFAULT_RULE["matrix"]
    # `rearrangement` names the model of the receptors being compared rather than a fixed
    # table, so it resolves here, against this run's species and locus. A paired run has
    # two models and one context, so it raises rather than scoring both chains with one
    # chain's prior; resolve_matrix says so.
    matrix = resolve_matrix(matrix, species, locus)
    table = cost_table if cost_table is not None else matrix
    continuous_vdjam = bool(neighborhood) and table == "vdjam" and (distance_rule or "native") == "native"
    context = precompute_v_loop_distances(species=species, v_regions=regions,
                                          mhc_class=mhc_class,
                                          **({"continuous_vdjam": True} if continuous_vdjam else {}),
                                          **({"matrix": table} if table is not None else {}))
    if continuous_vdjam and junction_prior is None:
        junction_prior = Path(__file__).resolve().parents[1] / "resources" / "junction-prior"
    if junction_prior is not None:
        from ..db.cache import sha256
        from ..match.junction_prior import JunctionPrior
        from ..match.score_rule import loci_for
        from seqtree import gapblock
        if not neighborhood or (distance_rule or "native") != "native":
            raise ValueError("--junction-prior requires a native neighborhood search")
        if not hasattr(gapblock, "endpoint_score_matrix"):
            raise RuntimeError("--junction-prior requires seqtree with float64 endpoint-penalty support")
        # The context model scales whichever base table the run scores with: the empirical
        # VDJAM table, or the codon-derived VDJAMr table for this species and locus. One
        # context model, either base; the manifest records which.
        context["junction_priors"] = {
            lane: JunctionPrior.from_counts(junction_prior, species=species, locus=lane,
                                            penalties=_prior_penalties(table, species, lane))
            for lane in loci_for(chains)
        }
        context["junction_prior_sha256"] = {
            filename: sha256(junction_prior / filename)
            for filename in ("transitions.tsv", "codon-origin-counts.tsv", "position-origin-context.tsv")
        }
    if weighting == "auto" and (distance_rule or "native") != "native":
        # `auto` means "shape the junction where it applies". A substituted geometry --
        # Hamming, Levenshtein, the edit bridge -- carries no per-position weights, so
        # that is a place it does not apply, and the default must resolve there rather
        # than refuse. Naming `ndn` outright against such a geometry still raises.
        weighting = "uniform"
    distance_options = {"scoring_geometry": distance_rule or "native",
                        "position_weighting": weighting,
                        "interface_weight": interface_weight}
    if table is not None:
        # Whatever the table, distances reach the reducer in the deployed unit, so the
        # margins and caps published against it keep their meaning.
        distance_options["cost_table_scale"] = context["distance_units"][0] / 4
    return context, distance_options, matrix, table


def _neighborhood_blocks(queries, fixed, targets, groups, backgrounds, context, *,
                         arm, threads, exclude_exact, locus, columns, source_masks=None, distance_options=None,
                         target_indices=None, pool_weights=None, parallel_reduction=False,
                         centring="none", panel_evidence=False, target_prior="none", shared=None,
                         distance_blocks=_distance_blocks):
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
    # Targets that share a restriction share their background pool, and differ only in
    # which epitope is excluded from it. Handing the reducer the pool once and each
    # target's excluded positions turns one catalogue scan per declared target into one
    # per distinct restriction; the aggregate is a count of pool keys inside each radius,
    # so it decomposes exactly into the shared count less the excluded keys.
    pool_sharing = None
    if shared is not None and pool_weights is None and target_indices is None:
        pool_keys, pool_of, dropped = shared
        order = {pool: index for index, pool in enumerate(dict.fromkeys(pool_of))}
        same_peptide = {}
        for peptide, pool in zip(peptides, pool_of, strict=True):
            if (peptide, pool) not in same_peptide:
                keys, removed = pool_keys[pool], excluded[peptide]
                found = np.searchsorted(keys, removed)
                inside = found < keys.size
                found = found[inside][keys[found[inside]] == removed[inside]]
                same_peptide[peptide, pool] = found.astype(np.uint32)
        pool_sharing = (
            [pool_keys[pool] for pool in order],
            [order[pool] for pool in pool_of],
            [np.union1d(positions, same_peptide[peptide, pool]).astype(np.uint32)
             for peptide, pool, positions in zip(peptides, pool_of, dropped, strict=True)],
        )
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
        for part in queries.with_row_index("_i").iter_slices(max(1, 4_000_000 // max(1, columns))):
            yield part["_i"].to_numpy(), np.full((part.height, len(groups)), -np.inf)
        return
    prior = None
    if target_prior == "catalogue-share":
        # Ordinary Bayes: the evidence terms are likelihood ratios, already divided by
        # the target's own pool size, so the prevalence of a target among the declared
        # references has to be stated rather than left to leak in through the distance.
        counts = np.array([len(members) for members in groups], dtype=float)
        total = counts.sum()
        prior = np.where(counts > 0, np.log2(np.maximum(counts, 1) / max(total, 1.)), -np.inf)
    shift = standardise = None
    if arm == "order-statistic":
        # The derived rule is the order-statistic tail itself, so the lane background is
        # not an optional centring for it -- it is the distribution the score is a
        # probability under. Asking for a different centring beside it would be asking
        # for two scores.
        if centring != "none":
            raise ValueError("the order-statistic arm is the tail; it takes no separate centring")
        centring = "tail-probability"
    if centring != "none":
        from ..evalue.neighborhood import (inverse_rank_centres, inverse_rank_standardisation,
                                           inverse_rank_tails)

        # A per-target constant. Ranking within one target is what the TCRvdb and
        # measured-NLV curves read, and a constant leaves it untouched wherever the
        # whole rank budget is reached; what it changes is the comparison *between*
        # targets of unequal reference count, which is where the size bias lives.
        sizes = [len(members) for members in groups]
        background = _background_distances(
            fixed, context, locus=locus, threads=threads, distance_options=distance_options,
            sample=_background_probes(fixed.height, max(sizes, default=0)))
        if centring == "standardised":
            # A positive affine map per target: the frozen score, centred on what a
            # target of that size expects and divided by the spread it expects, so the
            # ranking inside each target is identical and the targets are comparable.
            standardise = inverse_rank_standardisation(background, sizes)
        else:
            build = (inverse_rank_centres if centring == "order-statistic"
                     else inverse_rank_tails)
            shift = build(background, sizes)
    panel_bits = _panel_bits(queries, fixed, groups, locus) if panel_evidence else None
    ranked = rank_rows = None
    options = distance_options or {}
    # Fractional and weighted sums retain the original NumPy reduction order.
    native_scores = (weights is None and options.get("scoring_geometry", "native") == "native"
                     and options.get("cost_table_scale") is None)
    if arm in ("inverse-rank", "inverse-rank-distinct", "inverse-rank-shell",
               "inverse-rank-taper", "order-statistic"):
        ranked_type = getattr(gapblock, "RankedNeighborhood", None)
        extended = hasattr(ranked_type, "control_bins")
        if extended or (ranked_type is not None and native_scores and source_masks is None):
            reduce_controls = native_scores or (weights is None and arm != "inverse-rank-taper")
            mask_options = {}
            if source_masks is not None:
                mask_options = dict(target_exact_masks=[own.tolist() for own, _ in masks])
            # seqtree 1.6 takes the shared pool and the per-target exclusions; against an
            # older build the same targets are described one pool each, which is the same
            # answer at one catalogue scan per declared target.
            if pool_sharing is not None and "control_groups" in (ranked_type.__init__.__doc__ or ""):
                pools, pool_of, excluded_positions = pool_sharing
                if source_masks is not None:
                    mask_options["control_exact_masks"] = [
                        np.isin(pools[pool], other).tolist()
                        for pool, (_, other) in zip(pool_of, source_masks, strict=True)]
                ranked = ranked_type(groups, pools, control_groups=pool_of,
                                     control_excluded=[p.tolist() for p in excluded_positions],
                                     **mask_options)
            else:
                if source_masks is not None:
                    mask_options["control_exact_masks"] = [other.tolist() for _, other in masks]
                ranked = ranked_type(groups, controls, **mask_options)
            offsets = ranked.rank_offsets
            result_budget = 64 * 1024 * 1024
            bytes_per_row = offsets[-1] * 5 * np.dtype(np.float64).itemsize
            if bytes_per_row:
                rank_rows = result_budget // bytes_per_row
                if not rank_rows:
                    ranked = None
    workers = min(threads, len(groups)) if parallel_reduction and target_indices is None else 1
    for rows, native, _ in distance_blocks(queries, fixed, context, threads=threads,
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
                        centre=None if shift is None else shift[column])
            yield rows, _finish_scores(scores, panel_bits, rows, standardise, prior)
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
                        centre=None if shift is None else shift[column],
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
                    centre=None if shift is None else shift[column], **settings)

        if workers > 1:
            # Native distances are already complete. Share the plane and write disjoint score columns.
            span = (len(groups) + workers - 1) // workers
            starts = range(0, len(groups), span)
            stops = (min(start + span, len(groups)) for start in starts)
            with threadpool_limits(limits=1, user_api="blas"), ThreadPoolExecutor(max_workers=workers) as pool:
                list(pool.map(score_targets, starts, stops))
        else:
            score_targets(0, len(groups))
        yield rows, _finish_scores(scores, panel_bits, rows, standardise, prior)


def _collect_neighborhood(queries, blocks, labels, null_source, *, maxima_only):
    import numpy as np

    base = None if maxima_only else np.full((queries.height, len(labels)), -np.inf)
    maximum = np.full(queries.height, -np.inf)
    winners = np.zeros(queries.height, dtype=np.intp)
    tied = np.zeros(queries.height, dtype=bool)
    equals = {}
    for rows, scores, *offset in blocks:
        # A lane with no declared target has no winner to record: every query is
        # unsupported, and ``_winning_scores`` says so by returning no index at all.
        maximum[rows], picked, tied[rows], block_equals = _winning_scores(scores)
        if picked is not None:
            winners[rows] = picked
        for row, columns in block_equals.items():
            equals[int(rows[row])] = columns
        if offset:
            # Only the historical reference-balanced arm has an offset. It
            # determines ties before shifting the selected maximum.
            maximum[rows] -= offset[0][:, 0]
        if base is not None:
            base[rows] = scores - offset[0] if offset else scores
    return base, _call_table(queries["query_id"], maximum, winners, tied, equals, labels,
                             null_source)


def _paired_neighborhood_catalogues(raw, model, species):
    import polars as pl
    from ..aggregate.candidates import PMHC

    lanes = {lane: _reference_keys(raw, model, lane) for lane in CHAINS}
    targets = pl.concat([_declared_targets(rows) for rows, _ in lanes.values()]).unique().sort(PMHC)
    if targets.is_empty():
        raise ValueError(f"{species} reference has no eligible pMHC targets")
    return {lane: _catalogue(rows, fixed, species=species, locus=lane, declared_axis=targets, source_counts=False)
            for lane, (rows, fixed) in lanes.items()}


def _paired_neighborhood_components(queries, catalogues, context, *, arm, threads, exclude_exact,
                                    distance_options=None, target_indices=None, weaker=False):
    import numpy as np
    from ..evalue.v_alleles import _eligible

    eligible = queries.with_row_index("_pair_row").filter(_eligible("ab", "native", 5))
    columns = max(max(fixed.height, targets.height) for fixed, targets, *_ in catalogues.values())

    def lane_blocks(lane):
        fixed, targets, groups, backgrounds, _, shared = catalogues[lane]
        return _neighborhood_blocks(
            eligible, fixed, targets, groups, backgrounds, context,
            arm=arm, threads=threads, exclude_exact=exclude_exact, locus=lane, columns=columns,
            distance_options=distance_options, target_indices=target_indices, parallel_reduction=weaker,
            shared=shared,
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
                                distance_options=None, target_indices=None, reference_balanced=False):
    for rows, linked, marginal in _paired_neighborhood_components(
        queries, catalogues, context, arm=arm, threads=threads, exclude_exact=exclude_exact,
        distance_options=distance_options, target_indices=target_indices, weaker=reference_balanced,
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
def _winning_scores(base):
    """Return row maxima, first winners, tie flags and all tied indices."""
    import numpy as np

    maximum = base.max(axis=1, initial=-np.inf)
    at_maximum = np.isfinite(maximum[:, None]) & (base == maximum[:, None])
    tied = np.isfinite(maximum) & (at_maximum.sum(axis=1) > 1)
    winners = base.argmax(axis=1) if base.shape[1] else None
    equals = {int(row): np.flatnonzero(at_maximum[row]).tolist()
              for row in np.flatnonzero(tied)}
    return maximum, winners, tied, equals


def _call_table(query_ids, maximum, winners, tied, equals, labels, null_source):
    import numpy as np
    import polars as pl

    from ..db.schema import most_specific_pmhc

    labels = np.asarray(labels, dtype=object)
    # A pMHC written at two field resolutions is one answer. Resolve those before anything
    # reads `tied`, so the flag means two genuinely different peptide-MHC hypotheses.
    for row, columns in list(equals.items()):
        refined = most_specific_pmhc(columns, labels)
        if refined is not None:
            winners[row] = refined
            tied[row] = False
            equals.pop(row)
    finite = np.isfinite(maximum)
    supported = finite & ~tied
    target = labels[winners] if len(labels) else None
    # Preserve every tied label in the exported match list.
    matches = [None] * len(query_ids)
    if len(labels):
        for row in range(len(query_ids)):
            if not finite[row]:
                continue
            columns = equals.get(row, [int(winners[row])])
            matches[row] = ";".join(str(labels[column]) for column in columns)
    table = pl.DataFrame({
        "query_id": query_ids,
        "target": pl.Series(np.where(supported, target, None).tolist(), dtype=pl.String),
        "targets": pl.Series(matches, dtype=pl.String),
        "maximum": pl.Series(np.where(finite, maximum, np.nan)).fill_nan(None),
        "score": pl.Series(np.where(supported, maximum, np.nan)).fill_nan(None),
        "tied": tied,
    })
    if null_source is not None:
        table = table.with_columns(pl.lit("null").alias("outcome"),
                                   pl.lit(null_source).alias("null_source"))
    return table


def _target_axis(targets):
    import json
    import polars as pl

    labels = [json.dumps(target, separators=(",", ":")) for target in targets.iter_rows()]
    return pl.DataFrame({"target": pl.Series(labels, dtype=pl.String), "mhc_class": targets["mhc_class"]})


def _score_sources():
    """The modules whose code decides a score, digested into every manifest."""
    from seqtree import _core
    from ..evalue import neighborhood as reducer
    from ..match import geometry

    from .. import config, reference
    from ..aggregate import assayed_targets
    from . import paired_input, scoring
    from ..match import contacts, score_rule

    return (reducer, geometry, config, contacts, score_rule, scoring, reference, assayed_targets, paired_input, _core)


def _score_binding(reference_keys, exclude_exact, *, context, species="mouse", locus="paired",
                   reference_population="curated-benchmark", tie_policy="abstain",
                   distance_options=None, neighborhood=DEFAULT_NEIGHBORHOOD):
    from hashlib import sha256 as digest
    from importlib.metadata import version
    from importlib.resources import files
    from ..db.cache import sha256

    # Compare resolved scoring inputs. A file path alone would change across machines
    # and a table name alone would survive a change to the actual residue costs.
    options = distance_options or {}
    matrix = context["matrix"]
    continuous = context["costs"].dtype.kind == "f"
    geometry = {
        "matrix": "custom" if isinstance(matrix, Path) else matrix,
        "costs_sha256": digest(context["costs"].astype("<f8" if continuous else "<i4", copy=False).tobytes()).hexdigest(),
        "v_regions": context["v_regions"],
        "mhc_class": context["mhc_class"],
        "distance": options.get("scoring_geometry", "native"),
        "position_weighting": options.get("position_weighting", "uniform"),
        "interface_weight": options.get("interface_weight", 0.0),
        "maximum_substitution_cost": context["distance_units"][0],
    }

    if continuous:
        geometry["fixed_gap_and_v_loop_scale"] = geometry.pop("maximum_substitution_cost")
        if "junction_prior_sha256" not in context:
            geometry["arithmetic"] = "static source-precision VDJAM, float64"
    if "junction_prior_sha256" in context:
        from ..match.score_rule import loci_for
        from ..match import junction_prior
        geometry["junction_prior"] = {
            "counts_sha256": context["junction_prior_sha256"],
            "arithmetic": "float64 source VDJAM, V regions, junction costs, position weights and ranking",
            "empirical_costs_sha256": digest(context["loop_costs"].astype("<f8", copy=False).tobytes()).hexdigest(),
            "derivation_sha256": sha256(Path(junction_prior.__file__)),
            "evidence": "junction length, position and preceding amino acid",
            "projection": junction_prior.PROJECTION,
            "scale": {lane: context["junction_priors"][lane].scale for lane in loci_for(CHAINS[locus])},
        }

    copies, hv4, framework = V_REGION_COPIES[context["v_regions"]]
    weights = {"cdr1": copies, "cdr2": copies, "cdr25": hv4}
    if framework:
        weights["framework_mhc"] = framework
    if geometry["distance"] != "affine-cdr3":
        weights["cdr3"] = 3
    if geometry["distance"] in ("hamming", "levenshtein"):
        weights = {}
    return {
        "species": species, "locus": locus, "reference_population": reference_population,
        "tie_policy": tie_policy,
        "exact_hits_excluded": exclude_exact, "reference_keys": reference_keys,
        "score_geometry": geometry,
        "software": {package: version(package) for package in ("vdjmatch", "seqtree", "vdjtools")},
        "v_loop_model_sha256": sha256(Path(str(files("vdjmatch.resources") / "vloops" / f"{species}_v_loops.tsv"))),
        "source_sha256": sha256(Path(str(files("vdjmatch") / "cli" / "score.py"))),
        "region_weights": weights,
        # Historical key name, kept because recorded receipts assert on it.
        "competitive_rule": {"neighborhood": neighborhood, "distance_unit": 1,
                             "junction_trim": [3, 2]},
        "score_sources_sha256": {module.__name__: sha256(Path(module.__file__))
                                 for module in _score_sources()},
    }
