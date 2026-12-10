"""The neighbourhood-enrichment score, and the one property every use of it rests on."""
import numpy as np
import pytest

from vdjmatch.match.cluster import (NOISE, cluster_enrichment, neighbourhood_enrichment)


def _neighbours():
    # Three receptors: the first has two neighbours inside eps, the second one, the third none.
    return [np.array([0.5, 1.0, 4.0]), np.array([0.5, 9.0]), np.array([])]


def test_ranking_is_invariant_to_the_shared_factor():
    """The whole statistic rests on this: eps is in scoring units and the mass is a
    Hamming-one probability, so the absolute value carries an unknown shared factor. Only
    the ranking is ever used, and the ranking must not see that factor."""
    mass = np.array([1e-6, 1e-3, 1e-5])
    one = neighbourhood_enrichment(_neighbours(), 1.0, mass)
    other = neighbourhood_enrichment(_neighbours(), 1.0, mass / 17.0)
    assert np.array_equal(np.argsort(one), np.argsort(other))
    assert np.allclose(other, one * 17.0)


def test_counts_respect_the_radius():
    mass = np.ones(3)
    inside = neighbourhood_enrichment(_neighbours(), 1.0, mass)
    wider = neighbourhood_enrichment(_neighbours(), 5.0, mass)
    assert list(inside) == [2.0, 1.0, 0.0]
    assert list(wider) == [3.0, 1.0, 0.0]


@pytest.mark.parametrize("absent", [np.nan, 0.0])
def test_a_missing_mass_never_gates_a_receptor_out(absent):
    """An absent expectation is not evidence against the receptor, so it scores inf and
    sorts to the top rather than to the bottom."""
    enrichment = neighbourhood_enrichment(_neighbours(), 1.0, np.array([absent, 1e-3, 1e-5]))
    assert enrichment[0] == np.inf


def test_cluster_score_is_the_median_so_one_inf_cannot_carry_it():
    enrichment = np.array([1.0, 2.0, np.inf, 5.0])
    labels = np.array([0, 0, 0, NOISE])
    scores = cluster_enrichment(labels, enrichment)
    assert scores[0] == scores[1] == scores[2] == 2.0
    assert np.isnan(scores[3])
