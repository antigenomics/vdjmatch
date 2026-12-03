"""Distance read as evidence, so that the rank score adds like with like.

``evalue.calibration`` turns a receptor distance into ``log2`` odds that the pair shares a
peptide-MHC target, estimated per target and shrunk toward the pooled curve by the amount
each target's own uncertainty warrants. These tests pin the three pieces -- the log-odds,
its sampling variance, the DerSimonian-Laird between-target variance -- and the one
property that makes the arm comparable with the deployed score: supplying the identity
map reproduces the deployed similarity term exactly.
"""
import numpy as np
import pytest

from vdjmatch.evalue.calibration import (
    DistanceEvidence, log_odds, log_odds_variance, shrink,
)
from vdjmatch.evalue.neighborhood import neighborhood_score

EDGES = np.arange(0.0, 25.0, 4.0)


def test_the_log_odds_is_the_jeffreys_ratio_of_the_two_rates():
    same, different = np.array([9.0, 1.0]), np.array([1.0, 99.0])
    expected = (np.log2((same + .5) / (same.sum() + 1))
                - np.log2((different + .5) / (different.sum() + 1)))
    assert log_odds(same, different) == pytest.approx(expected)
    # Jeffreys, not Laplace: an empty bin is half a count, not one.
    assert log_odds([0.0, 1.0], [1.0, 1.0])[0] == pytest.approx(
        np.log2(.5 / 2) - np.log2(1.5 / 3))


def test_evidence_falls_as_distance_grows_when_the_near_bins_hold_the_same_target():
    near = log_odds([80.0, 15.0, 5.0], [5.0, 15.0, 80.0])
    assert near[0] > 0 > near[-1]
    assert list(near) == sorted(near, reverse=True)


def test_the_variance_is_the_delta_method_sum_of_reciprocals_in_bits_squared():
    same, different = np.array([9.0]), np.array([99.0])
    nats = 1 / (same + .5) + 1 / (different + .5)
    assert log_odds_variance(same, different) == pytest.approx(nats / np.log(2) ** 2)
    # More counts, less uncertainty, in every bin.
    assert np.all(log_odds_variance([100.0], [100.0]) < log_odds_variance([2.0], [2.0]))


def test_targets_that_agree_within_their_noise_are_pooled_completely():
    """tau^2 = 0 is not a failure of the estimator: it is its verdict."""
    estimates = np.tile(np.array([2.0, -1.0, -4.0]), (5, 1))
    variances = np.full((5, 3), 0.25)
    shrunk, pooled, tau_squared, weight = shrink(estimates, variances)
    assert tau_squared == pytest.approx(np.zeros(3))
    assert weight == pytest.approx(np.zeros((5, 3)))
    assert shrunk == pytest.approx(estimates)
    assert pooled == pytest.approx(estimates[0])


def test_a_sparse_target_borrows_more_strength_than_a_dense_one():
    estimates = np.array([[3.0, -5.0], [3.0, -1.0], [3.0, -3.0]])
    variances = np.array([[.02, .02], [.02, .02], [4.0, 4.0]])
    shrunk, pooled, tau_squared, weight = shrink(estimates, variances)
    # The first bin is where all three agree exactly, so there is nothing to keep apart.
    assert tau_squared[0] == 0 and tau_squared[1] > 0
    # The weight is tau^2 / (tau^2 + s^2), so it falls with the target's own variance.
    assert weight[2, 1] < weight[0, 1]
    # Every shrunk estimate lies between its own and the pooled curve, never outside.
    for row, own in enumerate(estimates):
        assert np.all((shrunk[row] - pooled) * (own - pooled) >= 0)
        assert np.all(np.abs(shrunk[row] - pooled) <= np.abs(own - pooled) + 1e-12)
    assert shrunk[2, 1] == pytest.approx(
        weight[2, 1] * estimates[2, 1] + (1 - weight[2, 1]) * pooled[1])


def test_the_between_target_variance_is_the_dersimonian_laird_moment():
    """Pinned against the estimator written out by hand, not against a remembered number."""
    estimates = np.array([[1.0], [2.0], [5.0]])
    variances = np.array([[1.0], [.5], [2.0]])
    precision = 1 / variances
    total = precision.sum(axis=0)
    pooled = (precision * estimates).sum(axis=0) / total
    scatter = (precision * (estimates - pooled) ** 2).sum(axis=0)
    spare = total - (precision ** 2).sum(axis=0) / total
    _, got_pooled, tau_squared, _ = shrink(estimates, variances)
    assert got_pooled == pytest.approx(pooled)
    assert tau_squared == pytest.approx(max(0.0, (scatter[0] - 2) / spare[0]))


def test_a_single_target_has_no_between_target_spread_to_measure():
    shrunk, pooled, tau_squared, _ = shrink([[1.0, -2.0]], [[.5, .5]])
    assert tau_squared == pytest.approx(np.zeros(2))
    assert pooled == pytest.approx([1.0, -2.0])
    assert shrunk == pytest.approx(np.array([[1.0, -2.0]]))


def test_the_map_interpolates_between_bin_centres_and_holds_its_ends():
    curve = np.array([[4.0, 0.0, -4.0]])
    evidence = DistanceEvidence([0.0, 2.0, 4.0, 6.0], curve)
    assert evidence.centres == pytest.approx([1.0, 3.0, 5.0])
    assert evidence.bits([1.0, 3.0, 5.0], 0) == pytest.approx([4.0, 0.0, -4.0])
    assert evidence.bits([2.0], 0) == pytest.approx([2.0])
    # Constant outside the measured range: no extrapolated bits.
    assert evidence.bits([-10.0, 0.0], 0) == pytest.approx([4.0, 4.0])
    assert evidence.bits([6.0, 1000.0], 0) == pytest.approx([-4.0, -4.0])
    assert evidence([1.0], 0) == pytest.approx(evidence.bits([1.0], 0))


def test_calibration_recovers_a_decaying_same_target_rate():
    rng = np.random.default_rng(20261203)
    distances, labels, targets = [], [], []
    for name, pairs, scale in (("dense", 4000, 2.0), ("other", 4000, 10.0), ("rare", 15, 2.0)):
        d = rng.uniform(0, 24, pairs)
        distances.append(d)
        labels.append(rng.random(pairs) < np.exp(-d / scale))
        targets.append(np.repeat(name, pairs))
    evidence = DistanceEvidence.calibrate(
        np.concatenate(distances), np.concatenate(labels), np.concatenate(targets), edges=EDGES)
    assert evidence.targets == ["dense", "other", "rare"]
    dense = evidence.curves[0]
    assert dense[0] > 0 > dense[-1]
    assert list(dense) == sorted(dense, reverse=True)
    # The tight target keeps its own faster decay; the rare one cannot pay for its own.
    assert dense[-1] < evidence.pooled[-1]
    own = log_odds(*(np.bincount(
        np.clip(np.digitize(distances[2], EDGES) - 1, 0, len(EDGES) - 2)[mask],
        minlength=len(EDGES) - 1).astype(float) for mask in (labels[2], ~labels[2])))
    assert np.abs(evidence.curves[2] - evidence.pooled).max() < np.abs(own - evidence.pooled).max()


@pytest.mark.parametrize("call, message", [
    (lambda: log_odds([1.0], [1.0, 2.0]), "same shape"),
    (lambda: log_odds([-1.0], [1.0]), "nonnegative"),
    (lambda: log_odds([0.0], [0.0]), "same-target and different-target"),
    (lambda: shrink([[1.0]], [[0.0]]), "finite and positive"),
    (lambda: shrink([[np.inf]], [[1.0]]), "estimates must be finite"),
    (lambda: shrink([[1.0, 2.0]], [[1.0]]), "same shape"),
    (lambda: DistanceEvidence([0.0, 1.0], [[1.0, 2.0]]), "one more bin edge"),
    (lambda: DistanceEvidence([0.0, 1.0, 1.0], [[1.0, 2.0]]), "must increase"),
    (lambda: DistanceEvidence([0.0, 1.0], [[np.nan]]), "finite in every bin"),
    (lambda: DistanceEvidence([0.0, 1.0], [[1.0]], ["a", "b"]), "one curve per target"),
    (lambda: DistanceEvidence.calibrate([1.0], [True, False], ["a"], edges=EDGES), "same pairs"),
    (lambda: DistanceEvidence.calibrate([], [], [], edges=EDGES), "at least one"),
])
def test_a_malformed_calibration_is_refused(call, message):
    with pytest.raises(ValueError, match=message):
        call()


TARGET = np.array([[0.0, 3.0, 9.0, np.inf], [12.0, 2.0, np.inf, 5.0]])
CONTROL = np.array([[4.0, 11.0, 20.0], [1.0, 8.0, 30.0]])


def test_the_identity_map_reproduces_the_deployed_similarity_term_exactly():
    """The arm has to be comparable with the baseline, so its neutral point is pinned."""
    deployed = neighborhood_score(TARGET, CONTROL, arm="inverse-rank")
    identity = neighborhood_score(TARGET, CONTROL, arm="inverse-rank",
                                  calibration=lambda mean: -mean)
    assert identity == pytest.approx(deployed)


def test_a_calibrated_distance_changes_the_score_it_is_meant_to_change():
    evidence = DistanceEvidence([0.0, 4.0, 8.0, 24.0], [[3.0, -1.0, -6.0]])
    calibrated = neighborhood_score(TARGET, CONTROL, arm="inverse-rank",
                                    calibration=lambda mean: evidence.bits(mean, 0))
    deployed = neighborhood_score(TARGET, CONTROL, arm="inverse-rank")
    assert np.isfinite(calibrated).all()
    assert not np.allclose(calibrated, deployed)
    # Bits, not cost units: a near neighbourhood now earns positive evidence.
    assert calibrated[0] > 0


@pytest.mark.parametrize("arm", ["inverse-rank", "inverse-rank-distinct",
                                 "inverse-rank-shell", "inverse-rank-taper"])
def test_every_inverse_rank_arm_accepts_the_calibration(arm):
    assert neighborhood_score(TARGET, CONTROL, arm=arm,
                              calibration=lambda mean: -mean) == pytest.approx(
        neighborhood_score(TARGET, CONTROL, arm=arm))


def test_the_calibration_refuses_what_it_cannot_mean():
    with pytest.raises(ValueError, match="inverse-rank arm"):
        neighborhood_score(TARGET, CONTROL, arm="hard", calibration=lambda mean: -mean)
    with pytest.raises(ValueError, match="fixes the distance unit at one"):
        neighborhood_score(TARGET, CONTROL, arm="inverse-rank", distance_unit=2.0,
                           calibration=lambda mean: -mean)


CATALOGUE = [("CASSIRSSYEQYF", "TRBV19*01", "A"), ("CASSIRSSYEQFF", "TRBV19*01", "A"),
             ("CASSIRASYEQYF", "TRBV19*01", "A"), ("CASSLAPGATNEKLFF", "TRBV7-9*01", "B"),
             ("CASSLAPGATNEKLYF", "TRBV7-9*01", "B"), ("CASSLAPGQTNEKLFF", "TRBV7-9*01", "B")]


def catalogue(records=CATALOGUE):
    return tuple(list(column) for column in zip(*records))


def test_the_catalogue_builder_reads_near_pairs_as_evidence_and_far_pairs_against():
    from vdjmatch.evalue.calibration import calibrate_catalogue

    evidence = calibrate_catalogue(*catalogue(), edges=[0.0, 20.0, 200.0])
    assert evidence.targets == ["A", "B"]
    assert evidence.bits([5.0], "A")[0] > 0 > evidence.bits([190.0], "A")[0]


def test_a_key_is_not_counted_as_its_own_neighbour():
    """One key per target leaves no same-target pair at all, which the builder must say."""
    from vdjmatch.evalue.calibration import calibrate_catalogue

    records = [(j, v, f"{t}{i}") for i, (j, v, t) in enumerate(CATALOGUE)]
    with pytest.raises(ValueError, match="same-target and different-target"):
        calibrate_catalogue(*catalogue(records), edges=[0.0, 20.0, 200.0])


def test_the_calibration_runs_in_the_geometry_it_calibrates():
    """Geometry options reach the owning distance, so the map cannot drift off the search."""
    from vdjmatch.evalue.calibration import calibrate_catalogue

    with pytest.raises(ValueError, match="v_loop_weight"):
        calibrate_catalogue(*catalogue(), edges=[0.0, 20.0, 200.0], v_loop_weight=7)
    with pytest.raises(TypeError, match="not_a_geometry_option"):
        calibrate_catalogue(*catalogue(), edges=[0.0, 20.0, 200.0], not_a_geometry_option=1)


@pytest.mark.parametrize("kwargs, message", [
    (dict(edges=[0.0, 20.0, 60.0, 200.0]), "hold no catalogue pair"),
    (dict(edges=[0.0]), "two increasing bin edges"),
    (dict(edges=[0.0, 20.0, 20.0]), "two increasing bin edges"),
])
def test_a_malformed_catalogue_calibration_is_refused(kwargs, message):
    from vdjmatch.evalue.calibration import calibrate_catalogue

    with pytest.raises(ValueError, match=message):
        calibrate_catalogue(*catalogue(), **kwargs)


def test_the_catalogue_builder_refuses_ragged_or_singleton_input():
    from vdjmatch.evalue.calibration import calibrate_catalogue

    junctions, v_genes, targets = catalogue()
    with pytest.raises(ValueError, match="the same keys"):
        calibrate_catalogue(junctions[:2], v_genes, targets, edges=[0.0, 200.0])
    with pytest.raises(ValueError, match="at least two catalogue keys"):
        calibrate_catalogue(junctions[:1], v_genes[:1], targets[:1], edges=[0.0, 200.0])
