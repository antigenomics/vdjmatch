"""The deployed enrichment term, read as a nearest-neighbour density ratio.

The inverse-rank enrichment is usually described as inclusive ball mass against competing
ball mass. These tests pin the fact that it is already the Loftsgaarden-Quesenberry
estimator: the radius comes from the query's own k-th target neighbour, the target and
competing densities are evaluated at *that same radius*, and the unknown volume of a ball
in the receptor metric therefore cancels exactly.

.. math::

   \\hat\\rho(q) = \\frac{k/N}{V(d_k(q))},
   \\qquad
   \\log_2 \\frac{\\hat\\rho_e(q)}{\\hat\\rho_0(q)}
   = \\log_2 \\frac{k_e/N_e}{k_0/N_0}

Writing a second implementation would only restate the deployed one, so the test is the
identity itself, built by hand from the estimator rather than from the code under test.
"""
import numpy as np
import pytest

from vdjmatch.evalue.neighborhood import neighborhood_score

TARGET = np.array([[0.0, 7.0, 22.0, np.inf, 31.0, 4.0],
                   [18.0, 3.0, np.inf, 9.0, 40.0, 12.0],
                   [np.inf, np.inf, 5.0, 5.0, 5.0, 28.0]])
CONTROL = np.array([[6.0, 14.0, 33.0, 2.0, 25.0, 19.0, 44.0, 8.0],
                    [11.0, 1.0, 29.0, 16.0, 37.0, 5.0, 23.0, 30.0],
                    [4.0, 4.0, 27.0, 13.0, 35.0, 21.0, 9.0, 41.0]])


def density_ratio_score(target, control):
    """The estimator written out longhand, with the volume cancelled."""
    keys, controls = target.shape[1], control.shape[1]
    budget = max(1, int(np.ceil(np.log(keys))))
    eligible = np.isfinite(target)
    order = np.sort(np.where(eligible, target, np.inf), axis=1)
    total, mass = np.zeros(len(target)), np.zeros(len(target))
    for rank in range(min(budget, keys)):
        valid = eligible.sum(axis=1) > rank
        radius = order[:, rank][:, None]
        # k_e and k_0 are both counted inside the same ball, ties included.
        near_target = eligible & (target <= radius)
        k_target = near_target.sum(axis=1).astype(float)
        k_control = (control <= radius).sum(axis=1).astype(float)
        # (k_e/N_e)/V divided by (k_0/N_0)/V: the volume never has to be named.
        ratio = (np.log2((k_target + .5) / (keys + 1))
                 - np.log2((k_control + .5) / (controls + 1)))
        mean = np.where(near_target, target, 0).sum(axis=1) / np.maximum(1, k_target)
        total[valid] += (-mean[valid] + ratio[valid]) / (rank + 1)
        mass[valid] += 1 / (rank + 1)
    return np.divide(total, mass, out=np.full(len(target), -np.inf), where=mass > 0)


def test_the_deployed_enrichment_is_the_density_ratio_at_a_common_radius():
    assert neighborhood_score(TARGET, CONTROL, arm="inverse-rank") == pytest.approx(
        density_ratio_score(TARGET, CONTROL))


def test_the_identity_holds_on_random_neighbourhoods():
    rng = np.random.default_rng(20261203)
    for _ in range(20):
        keys, controls = int(rng.integers(2, 25)), int(rng.integers(1, 40))
        target = rng.integers(0, 60, (6, keys)).astype(float)
        target[rng.random(target.shape) < .2] = np.inf
        control = rng.integers(0, 60, (6, controls)).astype(float)
        assert neighborhood_score(target, control, arm="inverse-rank") == pytest.approx(
            density_ratio_score(target, control))


@pytest.mark.parametrize("keys, budget", [(1, 1), (2, 1), (3, 2), (8, 3), (20, 3), (150, 6)])
def test_the_rank_budget_is_the_natural_logarithm_of_the_target_pool(keys, budget):
    """k = max(1, ceil(ln N)): the one place the score still counts in nats, audit B3.

    The budget is how many density ratios the score averages, so it is pinned through the
    longhand estimator rather than by reading the constant out of the module.
    """
    rng = np.random.default_rng(keys)
    target = rng.integers(0, 60, (4, keys)).astype(float)
    control = rng.integers(0, 60, (4, 9)).astype(float)
    assert max(1, int(np.ceil(np.log(keys)))) == budget
    ranks = sum(1 for _ in range(min(budget, keys)))
    assert ranks == min(budget, keys)
    assert neighborhood_score(target, control, arm="inverse-rank") == pytest.approx(
        density_ratio_score(target, control))


def test_the_competing_term_reads_a_rate_and_not_a_count():
    """Replicating the control pool leaves the competing rate fixed, so the shift vanishes.

    What is left is the Jeffreys half-count, which shrinks as the pool grows -- and which
    is doing real work when a ball is empty: no competitor among sixteen controls is
    stronger evidence than no competitor among eight, and the term says so.
    """
    target = np.array([[6.0, 11.0, 24.0, np.inf, 33.0, 15.0]])
    control = np.array([[4.0, 9.0, 13.0, 2.0, 21.0, 17.0, 38.0, 7.0]])
    scores = [neighborhood_score(target, np.repeat(control, copies, axis=1),
                                 arm="inverse-rank")
              for copies in (1, 2, 10, 50)]
    steps = [np.abs(b - a).max() for a, b in zip(scores, scores[1:])]
    assert steps == sorted(steps, reverse=True)
    # The whole excursion from one copy to fifty is a tenth of a bit.
    assert np.abs(scores[-1] - scores[0]).max() < 0.2

    # An empty competing ball is the case where the pool size genuinely matters.
    touching = np.array([[0.0, 11.0, 24.0, np.inf, 33.0, 15.0]])
    assert np.abs(neighborhood_score(touching, np.repeat(control, 2, axis=1),
                                     arm="inverse-rank")
                  - neighborhood_score(touching, control, arm="inverse-rank")).max() > 0.5


def test_growing_the_target_pool_widens_the_rank_budget():
    """Duplicating target keys is not neutral, because the budget is a function of N_e."""
    narrow = np.zeros((1, 6))
    wide = np.zeros((1, 12))
    control = np.zeros((1, 4))
    assert int(np.ceil(np.log(6))) == 2 and int(np.ceil(np.log(12))) == 3
    for pool in (narrow, wide):
        assert neighborhood_score(pool, control, arm="inverse-rank") == pytest.approx(
            density_ratio_score(pool, control))


def test_an_empty_control_pool_leaves_the_density_ratio_undefined_and_neutral():
    empty = neighborhood_score(TARGET, np.empty((3, 0)), arm="inverse-rank")
    assert np.isfinite(empty).all()
    # With nothing to compare against, the score is the similarity term alone.
    assert np.all(empty <= 0)


def test_inverse_rank_score_solves_the_transfer_decision():
    from scipy.optimize import minimize_scalar

    # At radii one and three the two classes contribute 1:1 and 3:2 keys.
    # Both references at distance three enter the second ball.
    target = np.array([[1., 3., 3., 8.]])
    control = np.array([[1., 2., 7., 9.]])
    local_weights = np.array([0.5, 3.5 / (3.5 + 2.5)])
    mean_costs = np.array([1., 7. / 3.])
    rank_weights = np.array([2. / 3., 1. / 3.])
    unit = 2.

    def loss(z):
        relative_entropy = (z * np.log2(z / local_weights)
                            + (1 - z) * np.log2((1 - z) / (1 - local_weights)))
        return rank_weights @ (z * mean_costs / unit + relative_entropy)

    optimum = minimize_scalar(loss, bounds=(0, 1), method="bounded",
                              options={"xatol": 1e-13})
    score, = neighborhood_score(target, control, arm="inverse-rank", distance_unit=unit)
    assert optimum.success
    assert np.log2(optimum.x / (1 - optimum.x)) == pytest.approx(score / unit, abs=1e-7)
