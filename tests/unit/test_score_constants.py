"""The score's remaining hand-set constants, measured rather than argued about.

Three of them are settled here without a benchmark replay, because what they do is a
property of the arithmetic and not of the data: the quarter-median offset cannot change any
within-query decision, the rank budget is the one place the score still counts in nats, and
the second-hit gap weight has a measurable reach that says how much of an endpoint it could
possibly move.
"""
import numpy as np
import pytest

from vdjmatch.cli.score import RULES
from vdjmatch.evalue.competitive import MAX_MIDPOINT_GAP_PER_CHAIN, reduced_hits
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


def test_the_second_hit_gap_weight_has_a_measurable_reach():
    """Its whole reach is the most it could move any endpoint, and on TRB that is tiny.

    The term is ``w * clip((d2 - d1)/2, 0, cap)``, so its entire range is ``|w| * cap``. On
    TRB the weight is the only positive one in the score -- a *closer* second hit is charged
    rather than credited -- and its reach is a hundredth of one maximal weighted
    substitution. A frozen endpoint that moves when it is zeroed was not stable.
    """
    reach = {}
    for lane, rule in RULES.items():
        chains = 2 if lane == "paired" else 1
        cap = MAX_MIDPOINT_GAP_PER_CHAIN * chains
        far = reduced_hits(np.array([0.0]), np.array([2.0 * cap]), np.array([np.inf]),
                           rule, chains)
        near = reduced_hits(np.array([0.0]), np.array([0.0]), np.array([np.inf]),
                            rule, chains)
        reach[lane] = float(abs(far - near)[0])
        assert reach[lane] == pytest.approx(abs(rule["second_hit_gap_weight"]) * cap)
    assert RULES["TRB"]["second_hit_gap_weight"] > 0
    assert RULES["TRA"]["second_hit_gap_weight"] < 0
    assert RULES["paired"]["second_hit_gap_weight"] < 0
    # One maximal weighted substitution of one chain is 3 x 4 = 12 units.
    assert reach["TRB"] < 0.02 * 12
    assert reach["TRA"] > 10 * reach["TRB"]


def test_zeroing_the_trb_second_hit_weight_leaves_the_nearest_hit_term_alone():
    """The candidate removes a term, so what it must not do is move the rest of the score."""
    first, second, background = np.array([3.0]), np.array([9.0]), np.array([40.0])
    deployed = reduced_hits(first, second, background, RULES["TRB"], 1)
    zeroed = reduced_hits(first, second, background,
                          {**RULES["TRB"], "second_hit_gap_weight": 0}, 1)
    gap = min((second - first)[0] / 2, MAX_MIDPOINT_GAP_PER_CHAIN)
    assert deployed - zeroed == pytest.approx(RULES["TRB"]["second_hit_gap_weight"] * gap)
    # With no second hit at all the two rules are the same score, as they must be.
    assert reduced_hits(first, first, background, RULES["TRB"], 1) == pytest.approx(
        reduced_hits(first, first, background,
                     {**RULES["TRB"], "second_hit_gap_weight": 0}, 1))


# --- the constants are multiples of one maximal substitution (promotion gate) -------------

def test_the_deployed_rules_are_the_scale_free_ones_at_the_deployed_unit():
    """Changing the substitution table must not silently change what a margin means."""
    from vdjmatch.cli.score import DEPLOYED_UNIT, LANE_CONSTANTS, lane_rules

    assert DEPLOYED_UNIT == 4
    for lane in LANE_CONSTANTS:
        assert lane_rules(lane) == RULES[lane]


@pytest.mark.parametrize("lane, substitutions", [
    ("paired", 3 / 2), ("TRA", 3), ("TRB", 17 / 16),
])
def test_each_margin_is_a_stated_number_of_maximal_substitutions(lane, substitutions):
    from vdjmatch.cli.score import DEPLOYED_UNIT, lane_rules

    assert RULES[lane]["margin_per_chain"] == pytest.approx(substitutions * DEPLOYED_UNIT)
    # Under a graded table one maximal substitution is 1885 units, and the margin follows.
    assert lane_rules(lane, 1885)["margin_per_chain"] == pytest.approx(substitutions * 1885)


def test_the_source_bonus_is_a_distance_per_bit_and_scales_with_the_table():
    from vdjmatch.cli.score import lane_rules

    assert RULES["TRB"]["source_bonus"] == pytest.approx(9 / 32)
    assert lane_rules("TRB", 1885)["source_bonus"] == pytest.approx(9 / 128 * 1885)
    for lane in ("TRA", "paired"):
        assert lane_rules(lane, 1885)["source_bonus"] == 0


def test_the_midpoint_cap_is_two_junction_edits_in_whatever_unit_the_table_uses():
    from vdjmatch.evalue.competitive import MIDPOINT_GAP_SUBSTITUTIONS, midpoint_cap

    assert MIDPOINT_GAP_SUBSTITUTIONS == 6
    assert midpoint_cap() == MAX_MIDPOINT_GAP_PER_CHAIN == 24
    assert midpoint_cap(1885) == 6 * 1885


def test_the_literal_floor_tracks_the_same_unit():
    from vdjmatch.cli.score import LITERAL_MIN_SCORE, literal_min_score

    assert literal_min_score() == LITERAL_MIN_SCORE == -24
    assert literal_min_score(1885) == -6 * 1885
