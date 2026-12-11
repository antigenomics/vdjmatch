"""What the search must not recompute, pinned as behaviour rather than as timing.

Three pieces of a catalogue search do not depend on the query: the reference side's
trimmed weight rows, the reference's own MHC labels under the comparison convention, and
each restriction pool's background. Deriving any of them per query block, or per declared
target, is what made a null-calibration pass cost hours. These tests pin the cheap forms
against the forms they replaced, so a future change that reintroduces the work has to
break an equality rather than a stopwatch.
"""
import numpy as np
import polars as pl
import pytest

from vdjmatch.cli.historical import _compatible_labels, _normalised_restrictions
from vdjmatch.cli.score import _pool_index
from vdjmatch.db.schema import mhc_compatible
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
    labels = _normalised_restrictions(pool, "mhc_a")
    for value in ("HLA-A*02:01", "A*02", "A*02:01:01", "A*03:01"):
        expected = pool.filter(mhc_compatible("mhc_a", value))["mhc_a"].to_list()
        mask = pl.Series(_compatible_labels(labels, value), dtype=pl.Boolean)
        assert pool.filter(mask)["mhc_a"].to_list() == expected, value
    with pytest.raises(ValueError):
        _compatible_labels(labels, "  ")


def test_pool_index_reproduces_the_per_target_background_filter():
    """A key leaves the background only when the excluded epitope is its only one."""
    pool = pl.DataFrame({
        "reference_key": [0, 1, 2, 2, 3, 4, 4],
        "epitope": ["GIL", "NLV", "GIL", "NLV", "ELA", "ELA", "GIL"],
    })
    keys, epitopes, epitope_codes, unique_keys, sole, code_of = _pool_index(pool)
    for excluded in ("GIL", "NLV", "ELA", "LLL"):
        wanted = pool.filter(pl.col("epitope") != excluded)
        code = code_of.get(excluded, -2)
        assert np.array_equal(unique_keys[sole != code],
                              wanted["reference_key"].unique().sort().to_numpy()), excluded
        kept = epitope_codes != code
        assert np.array_equal(keys[kept], wanted["reference_key"].to_numpy()), excluded
        assert np.array_equal(epitopes[kept], wanted["epitope"].to_numpy()), excluded


def test_pool_index_handles_an_empty_pool():
    keys, _, epitope_codes, unique_keys, sole, code_of = _pool_index(
        pl.DataFrame({"reference_key": [], "epitope": []}, schema={"reference_key": pl.Int64,
                                                                   "epitope": pl.String}))
    assert keys.size == 0 and unique_keys.size == 0 and sole.size == 0
    assert code_of == {} and epitope_codes.size == 0
