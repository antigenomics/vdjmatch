import numpy as np
import pytest

from vdjmatch.evalue import neighborhood_curve


def test_curve_uses_fixed_exposure_ties_and_weighted_zero_mass():
    inf = np.inf
    distances = [[0, 2, 2, inf], [inf, inf, inf, inf]]
    pools = [[0, 2, inf], [0, 0, 0]]
    result = neighborhood_curve(distances, pools, control_weights=[2, 1, 1])
    assert result["supported"].tolist() == [True, False]
    assert result["kth_distance"][0] == 2
    assert result["target_neighbors"][0] == 3
    assert result["cutoff"][0] == 3
    assert result["similarity"][0] == pytest.approx(-2 / 3)
    assert result["target_area"][0] == pytest.approx(5 / 12)
    assert result["control_area"][0] == pytest.approx(7 / 12)
    assert result["target_zero_mass"][0] == 1 / 4
    assert result["control_zero_mass"][0] == 1 / 2
    assert result["target_unreached_mass"][0] == 0
    assert result["target_masked_mass"][0] == 1 / 4
    assert result["log2_enrichment"][0] == pytest.approx(np.log2((5 / 3 + .5) / 5) - np.log2((7 / 4 + .5) / 4))
    assert np.isnan(result["log2_enrichment"][1])


def test_exact_only_tie_band_and_empty_control():
    result = neighborhood_curve([[0, 0, 2, np.inf]], [[]])
    assert result["target_neighbors"][0] == 2
    assert result["target_area"][0] == result["target_zero_mass"][0] == .5
    assert result["target_unreached_mass"][0] == .25
    assert not result["enrichment_available"][0]
    assert result["log2_enrichment"][0] == 0


def test_input_validation_and_zero_weights_fallback():
    expected = neighborhood_curve([[0, 2]], [[0, 2]])
    actual = neighborhood_curve([[0, 2]], [[0, 2]], control_weights=[0, 0])
    np.testing.assert_array_equal(expected["log2_enrichment"], actual["log2_enrichment"])
    with pytest.raises(ValueError, match="distances"):
        neighborhood_curve([[-1]], [[0]])
    with pytest.raises(ValueError, match="weight"):
        neighborhood_curve([[0]], [[0]], control_weights=[np.inf])
