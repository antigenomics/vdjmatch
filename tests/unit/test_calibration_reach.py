# 2026-12-03  C1 reach: a calibrated distance must survive whichever reduction a run takes,
# and must carry the *target's own* curve rather than the pooled one.
import numpy as np
import pytest

from vdjmatch.cli.paired_vx_base import _column_calibration
from vdjmatch.evalue.calibration import DistanceEvidence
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


def test_a_calibration_changes_the_ranked_score_it_is_meant_to_change():
    evidence = DistanceEvidence([0.0, 2.0, 4.0, 6.0], [[2.0, 0.0, -3.0]])
    assert _ranked(calibration=lambda mean: evidence.bits(mean, 0)) != pytest.approx(_ranked())


# --- the per-column binding -------------------------------------------------------------

CURVES = DistanceEvidence([0.0, 2.0, 4.0], [[3.0, 1.0], [-4.0, -6.0]], targets=["NLV", "GLC"])


def test_no_evidence_leaves_the_column_uncalibrated():
    assert _column_calibration(None, "NLV", lambda name: None) is None


@pytest.mark.parametrize("peptide", ["NLV", "GLC"])
def test_a_known_target_is_scored_on_its_own_curve_not_the_pooled_one(peptide):
    bound = _column_calibration(CURVES, peptide, lambda name: None)
    distances = np.array([1.0, 3.0])
    assert bound(distances) == pytest.approx(CURVES.bits(distances, peptide))
    # The two curves are far apart, so binding the wrong one is detectable.
    assert bound(distances) != pytest.approx(CURVES.bits(distances))


def test_an_unseen_target_falls_back_to_pooled_and_says_so():
    seen = []
    bound = _column_calibration(CURVES, "YLQ", seen.append)
    assert seen == ["calibration:pooled-fallback"]
    distances = np.array([1.0, 3.0])
    assert bound(distances) == pytest.approx(CURVES.bits(distances))
