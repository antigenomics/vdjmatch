"""The Methods equation, written out longhand, against the shipped scorer.

A reader of the paper gets one equation for the rank score,

    s_i = -mu_i + log2[ ((h_i + 1/2)/(N+1)) / ((b_i + 1/2)/(C+1)) ],

where N and C are the fixed sizes of the target and compatible other-peptide pools. The
competing pool was called M until 2 December 2026, which made M both that size and the
paired marginal evidence of equation (2) two paragraphs later.

averaged over the first max(1, ceil(log N)) eligible ranks with weights 1/i.
The shipped code computes it with partitions, bincounts and three fast paths
that switch on properties of the run, which is the right way to compute it and
the wrong way to read it. So here it is a second time, as slowly and literally
as the paper states it, on small random inputs where the naive version is
affordable. If the two ever disagree, either the paper or the code is wrong,
and this test says which numbers to look at.
"""
import math

import numpy as np
import pytest

from vdjmatch.evalue.neighborhood import neighborhood_score

INF = float("inf")


def methods_rank_score(target, control, control_weights=None):
    """One query's score, transcribed from the Methods equation."""
    fixed_target, fixed_control = len(target), len(control)
    weights = [1.0] * fixed_control if control_weights is None else list(control_weights)
    hits = sorted(d for d in target if math.isfinite(d))
    budget = max(1, math.ceil(math.log(fixed_target))) if fixed_target else 0
    terms = []
    for rank, radius in enumerate(hits[:budget], start=1):
        inside = [d for d in hits if d <= radius]
        target_mass = len(inside)
        mean_distance = sum(inside) / target_mass
        control_mass = sum(w for d, w in zip(control, weights) if d <= radius)
        if fixed_control:
            evidence = (math.log2((target_mass + .5) / (fixed_target + 1))
                        - math.log2((control_mass + .5) / (fixed_control + 1)))
        else:
            evidence = 0.0
        terms.append((-mean_distance + evidence) / rank)
    if not terms:
        return -INF
    return sum(terms) / sum(1 / rank for rank in range(1, len(terms) + 1))


def _random_block(seed, queries, target_keys, control_keys, masked=.3):
    """Integer distances with some keys masked out as ineligible."""
    rng = np.random.default_rng(seed)

    def block(keys):
        values = rng.integers(0, 12, size=(queries, keys)).astype(float)
        values[rng.random((queries, keys)) < masked] = INF
        return values

    return block(target_keys), block(control_keys)


@pytest.mark.parametrize("seed", range(8))
def test_shipped_score_is_the_published_equation(seed):
    target, control = _random_block(seed, queries=9, target_keys=40, control_keys=25)
    shipped = neighborhood_score(target, control, arm="inverse-rank")
    longhand = [methods_rank_score(t, c) for t, c in zip(target, control)]
    np.testing.assert_allclose(shipped, longhand)


def test_the_equation_holds_with_source_balanced_control_weights():
    target, control = _random_block(11, queries=7, target_keys=30, control_keys=18)
    rng = np.random.default_rng(3)
    raw = rng.random(control.shape[1]) + .25
    # The scorer rescales any nonnegative weights to mean one; hand it a vector
    # already at mean one so the longhand version can use it verbatim.
    weights = raw / raw.mean()
    shipped = neighborhood_score(target, control, arm="inverse-rank", control_weights=weights)
    longhand = [methods_rank_score(t, c, weights) for t, c in zip(target, control)]
    np.testing.assert_allclose(shipped, longhand)


def test_an_empty_control_pool_leaves_enrichment_at_zero():
    # Nothing to compete against, so the score is minus the rank-weighted mean
    # distance alone: two ranks at means 1 and 2, weights 1 and 1/2.
    target = np.array([[1., 3., INF]])
    empty = np.empty((1, 0))
    expected = -(1 + 2 / 2) / (1 + 1 / 2)
    assert neighborhood_score(target, empty, arm="inverse-rank")[0] == pytest.approx(expected)
    assert methods_rank_score(target[0], []) == pytest.approx(expected)


def test_a_query_with_no_eligible_hit_has_no_score():
    target = np.full((1, 6), INF)
    control = np.zeros((1, 6))
    assert neighborhood_score(target, control, arm="inverse-rank")[0] == -INF
    assert methods_rank_score(target[0], control[0]) == -INF


def test_ties_at_a_radius_enter_whole():
    # Three references sit at distance 2 and the first rank already admits all
    # of them, so the second rank repeats the same ball rather than adding one
    # reference at a time. Both readings of "inclusive" are only the same if
    # ties are counted whole.
    target = np.array([[2., 2., 2., 9.]])
    control = np.array([[2., 5., 9., INF]])
    assert methods_rank_score(target[0], control[0]) == pytest.approx(
        neighborhood_score(target, control, arm="inverse-rank")[0])
    inside = math.log2(3.5 / 5) - math.log2(1.5 / 5)
    assert methods_rank_score(target[0], control[0]) == pytest.approx(-2 + inside)


def test_the_rank_budget_is_the_log_of_the_fixed_pool_not_the_hit_count():
    # ceil(log 40) = 4 ranks are available, but a query with two eligible hits
    # averages two terms; a query with eight averages four.
    target = np.full((2, 40), INF)
    target[0, :2] = [1., 2.]
    target[1, :8] = np.arange(1., 9.)
    control = np.zeros((2, 10))
    shipped = neighborhood_score(target, control, arm="inverse-rank")
    np.testing.assert_allclose(shipped, [methods_rank_score(t, c)
                                         for t, c in zip(target, control)])
    assert max(1, math.ceil(math.log(40))) == 4


# --- The paired rule, and the offset that is constant across a query's targets


def methods_paired_score(linked, alpha, beta):
    """Two units of linked evidence and one of marginal, as Methods states it.

    The marginal unit is the weaker chain counted once for each chain, which
    puts it on the same two-chain scale as the linked evidence. When only one
    side is available there is nothing to mix, so the available side stands.
    """
    marginal = 2 * min(alpha, beta)
    if math.isinf(linked) or math.isinf(marginal):
        return max(linked, marginal)
    return (2 * linked + marginal) / 3


def test_the_paired_mix_is_two_parts_linked_to_one_part_marginal():
    from vdjmatch.cli.paired_vx_base import _combine_paired_neighborhood

    alpha = np.array([-3., -9., -4., -INF])
    beta = np.array([-5., -2., -INF, -7.])
    linked = np.array([-6., -4., -1., -INF])
    shipped = _combine_paired_neighborhood(linked, 2 * np.minimum(alpha, beta))
    longhand = [methods_paired_score(*row) for row in zip(linked, alpha, beta)]
    np.testing.assert_allclose(shipped, longhand)
    # The first query reads: linked -6, weaker chain -5, so (2*-6 + -10)/3.
    assert shipped[0] == pytest.approx((2 * -6 + 2 * -5) / 3)


def test_a_pair_is_never_stronger_than_its_weaker_chain_is_willing_to_support():
    from vdjmatch.cli.paired_vx_base import _combine_paired_neighborhood

    # One excellent chain cannot carry the pair on its own: raising alpha from
    # -9 to -1 while beta stays at -9 leaves the mixed score untouched.
    linked = np.array([-4., -4.])
    alpha = np.array([-9., -1.])
    beta = np.array([-9., -9.])
    mixed = _combine_paired_neighborhood(linked, 2 * np.minimum(alpha, beta))
    assert mixed[0] == mixed[1]


def test_the_offset_is_a_quarter_of_the_median_and_one_number_per_query():
    from vdjmatch.evalue.reference_balance import median_offset

    # Four finite target scores, median the mean of the two middle ones.
    scores = np.array([[-1., -2., -3., -4.], [-2., -6., -4., -INF]])
    offset = median_offset(scores)
    assert offset.shape == (2, 1)
    assert offset[0, 0] == pytest.approx(((-2) + (-3)) / 2 / 4)
    assert offset[1, 0] == pytest.approx(-4 / 4)
    # Subtracting one number per query cannot reorder that query's targets.
    shifted = scores - offset
    np.testing.assert_array_equal(np.argsort(shifted, axis=1), np.argsort(scores, axis=1))
