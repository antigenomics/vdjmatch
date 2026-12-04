"""The kernel odds compare acceptance in two fixed reference populations."""
import numpy as np
import pytest

from vdjmatch.evalue.neighborhood import neighborhood_score


def test_kernel_odds_use_class_means_and_fixed_denominators():
    target = np.array([[0, 12], [120000, 120012], [0, np.inf], [4, 4], [np.inf, np.inf]])
    control = np.array([[12, 12, 12], [120012, 120012, 120012], [12, 12, 12],
                        [4, 4, 4], [2, 4, 8]])
    scores = neighborhood_score(target, control, arm="kernel-odds")
    np.testing.assert_allclose(scores, [np.log2(1.5), np.log2(1.5), 0, 0, -np.inf], atol=1e-10)
    np.testing.assert_equal(neighborhood_score(target, control[:, :0], arm="kernel-odds"),
                            np.full(len(target), -np.inf))
    with pytest.raises(ValueError, match="uniform"):
        neighborhood_score(target, control, arm="kernel-odds", control_weights=[1, 2, 1])


@pytest.mark.parametrize("arm,h", [("transfer-1", 1.), ("transfer-12", 12.)])
def test_transfer_mixes_conditional_probabilities_and_retains_absolute_proximity(arm, h):
    # Three target keys give two occupied ranks. Ties at radius zero fill both.
    target = np.array([[0., 12., 24.], [120000., 120012., 120024.], [0., 0., 24.]])
    other = np.array([[12., 40.], [120012., 120040.], [12., 40.]])
    actual = neighborhood_score(target, other, arm=arm)
    target_fraction = np.array([1.5, 2.5]) / 4.
    other_fraction = np.array([.5, 1.5]) / 3.
    expected = np.average(target_fraction / (target_fraction + other_fraction)
                          * np.exp2(-np.array([0., 6.]) / h), weights=[1., .5])
    tied_probability = (2.5 / 4.) / (2.5 / 4. + .5 / 3.)
    np.testing.assert_allclose(actual, [np.log2(expected), np.log2(expected) - 120000. / h,
                                       np.log2(tied_probability)], atol=1e-10)
    np.testing.assert_equal(neighborhood_score(target, other[:, :0], arm=arm), np.full(3, -np.inf))


def test_rank_decision_conditions_the_optimum_before_averaging():
    target, other = [[0., 12., 24.]], [[12., 40.]]
    odds = (np.array([1.5, 2.5]) / 4) / (np.array([.5, 1.5]) / 3)
    utility = np.log2(odds) - [0., 6.]
    conditional_probability = 1 / (1 + np.exp2(-utility))
    expected = np.log2(np.average(conditional_probability, weights=[1., .5]))
    np.testing.assert_allclose(neighborhood_score(target, other, arm="rank-decision"), [expected])
    # An extremely distant finite target must remain distinct from abstention.
    np.testing.assert_equal(neighborhood_score([[100002]], [[100001]], arm="rank-decision"), [-100002.])
