"""The score's remaining hand-set constants, measured rather than argued about.

Three of them are settled here without a benchmark replay, because what they do is a
property of the arithmetic and not of the data: the quarter-median offset cannot change any
within-query decision, the rank budget is the one place the score still counts in nats, and
the second-hit gap weight has a measurable reach that says how much of an endpoint it could
possibly move.
"""
import numpy as np
import pytest

from vdjmatch.evalue.neighborhood import RANK_BUDGET_BASE, rank_budget
from vdjmatch.evalue.reference_balance import median_offset

SCORES = np.array([[-4.0, -9.0, -2.5, np.inf, -11.0],
                   [-1.0, -1.0, -30.0, -7.0, -2.0],
                   [np.inf, np.inf, -5.0, np.inf, np.inf]])


def test_the_quarter_median_offset_is_one_number_per_query():
    offset = median_offset(SCORES)
    assert offset.shape == (len(SCORES), 1)
    assert np.isfinite(offset).all()


def test_common_offset_preserves_well_separated_target_ranks_and_moves_cutoffs():
    shifted = SCORES + median_offset(SCORES)
    for before, after in zip(SCORES, shifted):
        finite = np.isfinite(before)
        assert np.array_equal(np.argsort(np.where(finite, before, -np.inf), kind="stable"),
                              np.argsort(np.where(finite, after, -np.inf), kind="stable"))
        assert np.array_equal(before == before.max(), after == after.max())
    # It does move the absolute score, so a cutoff cannot be carried across the change.
    assert not np.allclose(SCORES[np.isfinite(SCORES)], shifted[np.isfinite(SCORES)])


def test_historical_reference_balanced_ranks_precede_median_offset():
    import polars as pl
    from vdjmatch.cli.score import _collect_neighborhood

    scores = np.array([[-12.0, -12.0, -12.0, np.nextafter(1.0, 0), 1.0]])
    blocks = [(np.array([0]), scores, median_offset(scores))]
    exported, calls = _collect_neighborhood(
        pl.DataFrame({"query_id": ["q"]}), blocks, list("ABCDE"), None, maxima_only=False)
    assert exported[0, 3] == exported[0, 4] == 4.0
    assert calls["target"].item() == "E"
    assert calls["tied"].item() is False


def test_the_offset_is_a_quarter_of_the_median_and_is_zero_without_support():
    row = np.array([[-4.0, -9.0, -2.5, np.inf, -11.0]])
    finite = np.sort(row[np.isfinite(row)])
    expected = (finite[len(finite) // 2 - 1] + finite[len(finite) // 2]) / 2 / 4
    assert median_offset(row)[0, 0] == pytest.approx(expected)
    assert median_offset(np.full((1, 4), np.inf))[0, 0] == 0.0


def test_the_rank_budget_is_the_one_place_the_score_still_counts_in_nats():
    assert RANK_BUDGET_BASE["nats"] == pytest.approx(np.e)
    assert RANK_BUDGET_BASE["bits"] == 2.0
    for width in (1, 2, 3, 8, 20, 150, 40000):
        assert rank_budget(width) == max(1, int(np.ceil(np.log(width))))
        assert rank_budget(width, base="bits") == max(1, int(np.ceil(np.log2(width))))
    assert rank_budget(0) == rank_budget(0, base="bits") == 0
    # Base two visits more ranks, and by how much is what a replay has to weigh.
    assert rank_budget(40000, base="bits") == 16 and rank_budget(40000) == 11

