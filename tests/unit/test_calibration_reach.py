import numpy as np
import pytest

from vdjmatch.evalue.neighborhood import _ranked_neighborhood_score

# (rows, ranks, 5) with fields [radius, count, distance_sum, own, other], the shape the
# native reducer returns and the CLI slices per target.
AGGREGATES = np.array([
    [[1.0, 2.0, 1.0, 2.0, 1.0], [3.0, 4.0, 7.0, 4.0, 5.0]],
    [[2.0, 1.0, 2.0, 1.0, 2.0], [4.0, 3.0, 9.0, 3.0, 8.0]],
])
WIDTH, OTHER = 6, 10


def _ranked(**kwargs):
    return _ranked_neighborhood_score(AGGREGATES, WIDTH, OTHER, "inverse-rank", **kwargs)


def test_the_identity_map_reproduces_the_ranked_similarity_term_exactly():
    assert _ranked(calibration=lambda mean: -mean) == pytest.approx(_ranked())


@pytest.mark.parametrize("offset", [0.5, -2.0, 7.25])
def test_a_constant_shift_in_bits_shifts_the_ranked_score_by_that_constant(offset):
    # Every rank contributes (proximity + enrichment)/rank and the score divides by the
    # same 1/rank mass, so a constant added to proximity moves the score by exactly it.
    shifted = _ranked(calibration=lambda mean: -mean + offset)
    assert shifted == pytest.approx(_ranked() + offset)
