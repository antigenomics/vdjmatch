"""The order-statistic centring: what it removes, and what it must leave alone.

The inverse-rank similarity term is a negative mean distance inside a ball the query's
i-th nearest hit defines, and the i-th nearest of N draws from a background lands, in
expectation, at ``F**-1(i / (N + 1))``. A target with more references therefore scores
higher on that term for no reason but its size. These tests pin the arithmetic of the
correction and the one property the gold-tier curves depend on: a correction that is
constant within a target cannot reorder constructs inside it.
"""
from __future__ import annotations

import numpy as np
import pytest

from vdjmatch.evalue.neighborhood import (
    inverse_rank_centres,
    order_statistic_curve,
    order_statistic_proximity,
    rank_budget,
    _neighborhood_score,
)


def _background(size=200_000, seed=11):
    return np.random.default_rng(seed).uniform(0.0, 100.0, size)


def test_curve_is_the_running_mean_of_the_background_order_statistics():
    # On a uniform background F is the identity up to its range, so the j-th of N
    # references is expected at 100 * j / (N + 1); the term being centred is the mean
    # inside the ball, so rank i expects the mean of the first i of those.
    background = _background()
    for size in (10, 97, 1013):
        curve = order_statistic_curve(background, size)
        assert len(curve) == rank_budget(size)
        ranks = np.arange(1, len(curve) + 1)
        radii = 100.0 * ranks / (size + 1)
        assert np.allclose(curve, np.cumsum(radii) / ranks, atol=0.6)


def test_a_larger_reference_pool_expects_a_closer_hit_at_every_rank():
    background = _background()
    small, large = order_statistic_curve(background, 50), order_statistic_curve(background, 5_000)
    assert (small[: len(large)] > large[: len(small)]).all()
    assert order_statistic_proximity(background, 50) > order_statistic_proximity(background, 5_000)


def test_proximity_is_the_inverse_rank_weighted_mean_of_its_own_curve():
    background = _background()
    curve = order_statistic_curve(background, 733)
    weights = 1.0 / np.arange(1, len(curve) + 1)
    assert order_statistic_proximity(background, 733) == pytest.approx(
        float((curve * weights).sum() / weights.sum()))


def test_an_empty_background_or_an_empty_target_centres_nothing():
    assert order_statistic_proximity(np.zeros(0), 100) == 0.0
    assert not order_statistic_curve(np.zeros(0), 100).any()
    assert order_statistic_proximity(_background(), 0) == 0.0


def test_centres_are_one_curve_per_declared_target():
    background = _background()
    centres = inverse_rank_centres(background, [3, 300, 30_000])
    assert [len(c) for c in centres] == [rank_budget(3), rank_budget(300), rank_budget(30_000)]
    assert centres[0][0] > centres[1][0] > centres[2][0]


def _plane(rows, width, other, seed=3):
    rng = np.random.default_rng(seed)
    return rng.uniform(1.0, 80.0, (rows, width)), rng.uniform(1.0, 80.0, (rows, other))


def test_centring_shifts_a_target_by_a_constant_and_preserves_its_own_ranking():
    # The TCRvdb and measured-NLV curves read the ranking of constructs *within* one
    # target. A per-rank constant added to every construct cannot change it.
    target, control = _plane(64, 120, 400)
    plain = _neighborhood_score(target, control, arm="inverse-rank")
    centre = order_statistic_curve(_background(), 120)
    shifted = _neighborhood_score(target, control, arm="inverse-rank", centre=centre)
    weights = 1.0 / np.arange(1, len(centre) + 1)
    offset = float((centre * weights).sum() / weights.sum())
    assert np.allclose(shifted - plain, offset)
    assert (np.argsort(shifted) == np.argsort(plain)).all()


def test_centring_removes_the_reference_size_offset_between_two_targets():
    """Two targets whose references are drawn from the same background differ only in
    reference count, so every difference between their scores is size. The pool sizes,
    the control size and the distance scale mirror the measured LLL-LLW-ELA panel, where
    the uncentred term carries about eight units of pure size."""
    rng = np.random.default_rng(7)
    draw = lambda *shape: np.abs(rng.normal(60.0, 15.0, shape))
    control, big, small = draw(600, 1_131), draw(600, 898), draw(600, 87)
    background = draw(2_000_000)
    plain = [_neighborhood_score(own, control, arm="inverse-rank") for own in (big, small)]
    uncentred_gap = np.median(plain[0]) - np.median(plain[1])
    assert uncentred_gap > 5.0                      # the larger pool wins on size alone

    centred = [_neighborhood_score(own, control, arm="inverse-rank",
                                   centre=order_statistic_curve(background, own.shape[1]))
               for own in (big, small)]
    centred_gap = np.median(centred[0]) - np.median(centred[1])
    assert abs(centred_gap) < 0.2 * uncentred_gap


def test_the_tail_is_pool_size_neutral_at_each_targets_own_quantile():
    """A hit exactly where a target of its size is expected to have one is worth the
    same bits whatever that size is -- the limit is -log2(1 - 1/e) = 0.6617."""
    from vdjmatch.evalue.neighborhood import OrderStatisticTail

    background = _background(2_000_000, seed=17)
    for size in (2, 12, 898, 24_806):
        tail = OrderStatisticTail(background, size)
        expected = float(np.quantile(background, 1.0 / (size + 1)))
        assert tail(1, np.array([expected])) == pytest.approx(0.6617, abs=0.2)


def test_the_tail_pays_a_small_pool_more_for_the_same_radius():
    """At one fixed radius, the closer a hit is to impossible for that pool the more
    bits it earns -- which is the comparison a mean distance in its own units cannot
    make between targets of unequal size."""
    from vdjmatch.evalue.neighborhood import OrderStatisticTail

    background = _background(2_000_000, seed=19)
    radius = np.array([float(np.quantile(background, 0.001))])
    bits = [OrderStatisticTail(background, size)(1, radius) for size in (1, 12, 898, 24_806)]
    assert bits[0] > bits[1] > bits[2] > bits[3]
    assert bits[-1] == pytest.approx(0.0, abs=0.01)


def test_a_median_hit_is_about_one_bit_for_a_single_reference_and_none_for_many():
    from vdjmatch.evalue.neighborhood import OrderStatisticTail

    background = _background(2_000_000, seed=23)
    median = np.array([float(np.median(background))])
    assert OrderStatisticTail(background, 1)(1, median) == pytest.approx(1.0, abs=0.01)
    assert OrderStatisticTail(background, 898)(1, median) == pytest.approx(0.0, abs=0.01)


def test_the_tail_is_silent_without_a_background_or_beyond_the_pool():
    from vdjmatch.evalue.neighborhood import OrderStatisticTail, inverse_rank_tails

    assert OrderStatisticTail(np.zeros(0), 10)(1, np.array([3.0])) == 0.0
    assert OrderStatisticTail(_background(), 3)(9, np.array([3.0])) == 0.0
    assert [len(t) for t in inverse_rank_tails(_background(), [2, 300])] == [1, 6]


def test_standardisation_is_a_positive_affine_map_inside_each_target():
    """AUROC and average precision are rank statistics, and a target's own ranking is
    what the TCRvdb and measured-NLV curves read. One offset and one positive scale per
    target leave that ranking identical while making targets comparable."""
    from vdjmatch.evalue.neighborhood import inverse_rank_standardisation

    pairs = inverse_rank_standardisation(_background(), [3, 300, 30_000])
    assert all(scale > 0 for _, scale in pairs)
    offsets = [offset for offset, _ in pairs]
    scales = [scale for _, scale in pairs]
    assert offsets[0] > offsets[1] > offsets[2]      # a small pool expects a distant hit
    assert scales[0] > scales[1] > scales[2]         # and a more variable one

    target, control = _plane(48, 150, 500)
    plain = _neighborhood_score(target, control, arm="inverse-rank")
    offset, scale = inverse_rank_standardisation(_background(), [150])[0]
    assert (np.argsort((plain + offset) / scale) == np.argsort(plain)).all()


def test_the_spread_narrows_as_the_reference_pool_grows():
    from vdjmatch.evalue.neighborhood import order_statistic_spread

    background = _background()
    wide = order_statistic_spread(background, 40)
    narrow = order_statistic_spread(background, 40_000)
    assert wide[0] > narrow[0] > 0
    assert (order_statistic_spread(np.zeros(0), 10) == 1.0).all()


def test_the_catalogue_share_prior_is_one_bit_per_doubling():
    """The evidence terms are likelihood ratios, already divided by the target's own
    pool, so prevalence has to be stated. The ordinary Bayes prior is the target's share
    of the declared references, which doubles its weight for every doubling of the pool
    -- not the five bits per doubling a raw mean distance happens to carry."""
    counts = np.array([2.0, 4.0, 8.0, 1024.0])
    prior = np.log2(counts / counts.sum())
    assert np.allclose(np.diff(prior[:3]), 1.0)
    assert prior[-1] - prior[0] == pytest.approx(np.log2(512.0))


def test_the_order_statistic_arm_needs_no_coefficient_between_its_two_terms():
    """Both terms are log-odds in bits, so the distance unit cannot reweight them."""
    import numpy as np

    from vdjmatch.evalue.neighborhood import _neighborhood_score, inverse_rank_tails

    rng = np.random.default_rng(7)
    background = np.sort(rng.gamma(4, 300, 3000))
    target = rng.gamma(4, 300, (5, 40))
    control = rng.gamma(4, 300, (5, 400))
    tail = inverse_rank_tails(background, [target.shape[1]])[0]
    scored = [_neighborhood_score(target, control, arm="order-statistic", distance_unit=unit,
                                  centre=tail)
              for unit in (1.0, 1453.2629253072748)]
    assert np.array_equal(*scored), "the arm must pin its own unit, not take the caller's"


def test_the_background_distribution_is_continuous_so_the_score_can_resolve_ties():
    """A step empirical CDF gives the score at most one value per background point."""
    import numpy as np

    from vdjmatch.evalue.neighborhood import OrderStatisticTail

    background = np.sort(np.random.default_rng(3).gamma(4, 300, 200))
    tail = OrderStatisticTail(background, 30, sorted_already=True)
    radii = np.linspace(float(background[0]) / 4, float(background[20]), 1000)
    bits = tail(1, radii)
    assert np.all(np.diff(bits) <= 1e-12), "surprisal must fall as the radius grows"
    assert np.unique(bits).size > 900, "a step CDF would collapse these into ~20 values"
    # Below the smallest observation the segment runs to the origin rather than being
    # clipped, so a query nearer than the whole sample is still ranked against its peers.
    near = tail(1, np.array([background[0] / 8, background[0] / 2]))
    assert near[0] > near[1]


def test_every_target_shares_one_copy_of_the_lane_background():
    """A catalogue lane declares thousands of targets; one copy each is an OOM."""
    from vdjmatch.evalue.neighborhood import inverse_rank_tails
    import numpy as np

    background = np.sort(np.random.default_rng(1).gamma(4, 300, 5000))
    tails = inverse_rank_tails(background, [4, 11, 250] * 400)
    assert all(t.ordered is tails[0].ordered for t in tails)
    assert all(t._positions is tails[0]._positions for t in tails)
