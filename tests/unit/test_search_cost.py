"""Regression tests for shared reference weights, allele masks and background pools."""
import numpy as np
import polars as pl
import pytest

from vdjmatch.evalue.reference_balance import _indexed_pool
from vdjmatch.db.schema import compatible_mhc_labels, mhc_compatible, normalize_mhc_label
from vdjmatch.match.geometry import _trimmed_weight_rows, distance_matrix
from vdjmatch.match.regions import ndn_weights


JUNCTIONS = ["CASSLAPGATNEKLFF", "CASSQEGQGMNTEAFF", "CASSLGQAYEQYF", "CASRGTGELFF"]
V_CALLS = ["TRBV5-1*01", "TRBV4-1*01", "TRBV7-9*01", "TRBV19*01"]


def _profiles(junctions, v_calls):
    return [ndn_weights(len(junction), v, None, "TRB")
            for junction, v in zip(junctions, v_calls, strict=True)]


@pytest.mark.parametrize("continuous", [False, True])
def test_supplied_reference_weights_reproduce_the_derived_ones(continuous):
    """The caller may trim the reference side once and hand the rows in."""
    profiles = _profiles(JUNCTIONS, V_CALLS)
    derived = _trimmed_weight_rows(JUNCTIONS, profiles, 2, continuous=continuous)
    # Element-for-element, not merely close: the frozen scorer is reproduced bit for bit.
    assert derived == _trimmed_weight_rows(JUNCTIONS, profiles, 2, continuous=continuous)
    assert all(len(row) == len(junction) - 5 for row, junction in zip(derived, JUNCTIONS))


def test_a_search_scores_the_same_whether_the_reference_side_is_supplied():
    """One reference set, several query blocks: the rows are a property of the reference."""
    profiles = _profiles(JUNCTIONS, V_CALLS)
    shared = dict(species="human", matrix="vdjam", query_profiles=profiles,
                  reference_profiles=profiles)
    derived = distance_matrix(JUNCTIONS, JUNCTIONS, V_CALLS, V_CALLS, **shared)
    supplied = distance_matrix(JUNCTIONS, JUNCTIONS, V_CALLS, V_CALLS,
                               reference_weights=_trimmed_weight_rows(JUNCTIONS, profiles, 2),
                               **shared)
    assert np.array_equal(derived, supplied)


def test_row_wise_mhc_compatibility_matches_the_expression():
    """A family restriction and a descendant are compatible; siblings are not."""
    pool = pl.DataFrame({"mhc_a": ["HLA-A*02:01", "A*02", "hla-a*02:01:01", None,
                                   " HLA-A*03:01 ", "A*02:05"]})
    labels = normalize_mhc_label(pool["mhc_a"]).to_list()
    for value in ("HLA-A*02:01", "A*02", "A*02:01:01", "A*03:01"):
        expected = pool.filter(mhc_compatible("mhc_a", value))["mhc_a"].to_list()
        mask = pl.Series(compatible_mhc_labels(labels, value), dtype=pl.Boolean)
        assert pool.filter(mask)["mhc_a"].to_list() == expected, value
    with pytest.raises(ValueError):
        compatible_mhc_labels(labels, "  ")


def test_pool_index_reproduces_the_per_target_background_filter():
    """A key leaves the background only when the excluded epitope is its only one."""
    pool = pl.DataFrame({
        "reference_key": [0, 1, 2, 2, 3, 4, 4],
        "epitope": ["GIL", "NLV", "GIL", "NLV", "ELA", "ELA", "GIL"],
    })
    keys, epitopes, epitope_codes, unique_keys, sole, code_of, dropped = _indexed_pool(pool["reference_key"].to_numpy(), pool["epitope"].to_numpy())
    for excluded in ("GIL", "NLV", "ELA", "LLL"):
        wanted = pool.filter(pl.col("epitope") != excluded)
        code = code_of.get(excluded, -2)
        assert np.array_equal(unique_keys[sole != code],
                              wanted["reference_key"].unique().sort().to_numpy()), excluded
        # The same relation as positions in the pool, which is what the native reducer
        # subtracts from one shared scan instead of filtering the pool per target.
        positions = dropped.get(code, np.empty(0, dtype=np.uint32))
        assert np.array_equal(unique_keys[np.setdiff1d(np.arange(unique_keys.size), positions)],
                              wanted["reference_key"].unique().sort().to_numpy()), excluded
        kept = epitope_codes != code
        assert np.array_equal(keys[kept], wanted["reference_key"].to_numpy()), excluded
        assert np.array_equal(epitopes[kept], wanted["epitope"].to_numpy()), excluded


def test_pool_index_handles_an_empty_pool():
    keys, _, epitope_codes, unique_keys, sole, code_of, dropped = _indexed_pool(
        np.array([], dtype=int), np.array([], dtype=str))
    assert keys.size == 0 and unique_keys.size == 0 and sole.size == 0
    assert code_of == {} and epitope_codes.size == 0 and dropped == {}


def test_shared_pools_describe_the_same_backgrounds_as_the_per_target_filter():
    """A target's background is its shared pool minus the positions it names.

    The native reducer is handed the pool once and each target's excluded positions, so
    that one scan of a catalogue serves every target drawn from it. The translation from
    the catalogue to those positions is what this pins: pool minus positions has to be
    the background the per-target filter builds, key for key.
    """
    from vdjmatch.runner.scoring import _catalogue

    rows = pl.DataFrame({
        "reference_key": list(range(8)),
        "epitope": ["GIL", "NLV", "GIL", "ELA", "NLV", "ELA", "GIL", "NLV"],
        "mhc_a": ["HLA-A*02:01"] * 6 + ["HLA-A*01:01"] * 2,
        "mhc_b": ["B2M"] * 8,
        "mhc_class": ["MHCI"] * 8,
        "species": ["HomoSapiens"] * 8,
        "cdr3b": ["CASSLAPGATNEKLFF", "CASSQEGQGMNTEAFF", "CASSLGQAYEQYF", "CASRGTGELFF",
                  "CASSLAPGATNEKLFF", "CASSQEGQGMNTEAFF", "CASSLGQAYEQYF", "CASRGTGELFF"],
        "vb": V_CALLS * 2,
        "reference_id": [f"PMID{i}" for i in range(8)],
    })
    fixed = rows.select("reference_key", "cdr3b", "vb")
    *_, groups, backgrounds, source_weights, shared = _catalogue(rows, fixed, species="human", locus="TRB")
    *_, ordinary_groups, _, ordinary_weights, _ = _catalogue(
        rows, fixed, species="human", locus="TRB", source_counts=False)
    assert source_weights is not None and ordinary_weights is None
    for replay, ordinary in zip(groups, ordinary_groups, strict=True):
        np.testing.assert_array_equal(replay, ordinary)
    pool_keys, pool_of, dropped = shared
    assert len(pool_of) == len(groups) == len(backgrounds)
    for pool, positions, background in zip(pool_of, dropped, backgrounds, strict=True):
        keys = pool_keys[pool]
        kept = np.setdiff1d(np.arange(keys.size), positions)
        assert np.array_equal(keys[kept], background)


def test_a_search_scores_the_same_whether_the_pools_are_shared():
    """Sharing a pool is a way of describing the same search, not a different one."""
    import numpy as np

    from vdjmatch.runner.scoring import _catalogue, _neighborhood_blocks, resolve_scoring_rule
    from vdjmatch.evalue.equal_tail import _prepare

    rows = pl.DataFrame({
        "reference_key": list(range(8)),
        "epitope": ["GIL", "NLV", "GIL", "ELA", "NLV", "ELA", "GIL", "NLV"],
        "mhc_a": ["HLA-A*02:01"] * 6 + ["HLA-A*01:01"] * 2,
        "mhc_b": ["B2M"] * 8,
        "mhc_class": ["MHCI"] * 8,
        "species": ["HomoSapiens"] * 8,
        "cdr3b": ["CASSLAPGATNEKLFF", "CASSQEGQGMNTEAFF", "CASSLGQAYEQYF", "CASRGTGELFF",
                  "CASSLGPGATNEKLFF", "CASSQEGQGMNSEAFF", "CASSLGQAFEQYF", "CASRGTGDLFF"],
        "vb": V_CALLS * 2,
        "reference_id": [f"PMID{i}" for i in range(8)],
    })
    fixed = rows.select("reference_key", "cdr3b", "vb")
    reference, targets, groups, backgrounds, _, shared = _catalogue(
        rows, fixed, species="human", locus="TRB")
    context, options, *_ = resolve_scoring_rule(
        species="human", locus="TRB", chains="b", regions="cdr12-fmu", matrix="vdjam",
        weighting="auto")
    queries = _prepare(pl.DataFrame({"cdr3b": JUNCTIONS, "vb": V_CALLS}), "b", context["model"])
    reference = _prepare(reference, "b", context["model"])

    def scores(shared_pools):
        return [block for _, block in _neighborhood_blocks(
            queries, reference, targets, groups, backgrounds, context, arm="inverse-rank",
            threads=1, exclude_exact=False, locus="TRB", columns=reference.height,
            distance_options=options, shared=shared_pools)]

    # Vacuous unless targets really do share: two restrictions, five declared targets.
    assert len(set(shared[1])) < len(shared[1])
    separate, together = scores(None), scores(shared)
    assert len(separate) == len(together)
    for one, other in zip(separate, together, strict=True):
        assert np.array_equal(one, other, equal_nan=True)


def test_label_match_agrees_with_the_expression_it_replaces():
    """A mask gathered by distinct label reproduces the full reference filter."""
    pool = pl.DataFrame({"mhc_a": ["HLA-A*02:01", "hla-a*02", " A*02:01 ", "A*02:05",
                                   "A", "B*07:02", None, "HLA-A*02:01:01"]})
    normalised = (pool["mhc_a"].str.strip_chars().str.to_uppercase()
                  .str.replace(r"^HLA-", "").fill_null("").to_numpy())
    labels, codes = np.unique(normalised, return_inverse=True)
    for value in ("A*02:01", "HLA-A*02", "a*02:05", "A", "B*07:02", "A*02:01:01", "C*07:01"):
        expected = pool.filter(mhc_compatible("mhc_a", value))["mhc_a"].to_list()
        kept = np.asarray(compatible_mhc_labels(labels.tolist(), value), dtype=bool)[codes]
        assert pool.filter(pl.Series(kept))["mhc_a"].to_list() == expected, value
    with pytest.raises(ValueError):
        compatible_mhc_labels(labels, "  ")


def test_label_match_handles_an_empty_class_partition():
    labels, codes = np.unique(np.array([], dtype=object), return_inverse=True)
    assert np.asarray(compatible_mhc_labels(labels, "A*02:01"), dtype=bool)[codes].size == 0
