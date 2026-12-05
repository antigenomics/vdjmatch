"""Static endpoint rows recover the frozen scoring geometry on matched junctions."""

import numpy as np
import pytest
from seqtree import amino_acids, gapblock

from vdjmatch.cli.score import _endpoint_penalties
from vdjmatch.match import geometry
from vdjmatch.match.scoring import STANDARD_RESIDUES


@pytest.mark.skipif(not hasattr(gapblock, "endpoint_score_matrix"), reason="requires float64 endpoint scoring")
def test_endpoint_scores_preserve_static_unit_costs_and_fractional_position_costs():
    seqs = ["CASSLGQAYEQYF", "CASSAGQAYEQYF", "CASSLGAYEQYF", "CAAAF"]
    v = ["TRBV19*01"] * len(seqs)
    alphabet = amino_acids()
    costs = geometry._substitution_costs(matrix="vdjam")
    canonical = [alphabet.index(aa) for aa in STANDARD_RESIDUES]

    class FrozenPrior:
        def endpoint_rows_batch(self, junctions):
            return [costs[np.ix_([alphabet.index(aa) for aa in seq], canonical)] for seq in junctions]

    packed = _endpoint_penalties(FrozenPrior(), seqs)
    profiles = [list(range(1, len(s) + 1)) for s in seqs]
    for weights in (None, [[1]*len(s) for s in seqs]):
        args = dict(matrix="vdjam", allow_short=True, query_profiles=weights, reference_profiles=weights)
        fixed = geometry.distance_matrix(seqs, seqs, v, v, **args)
        dynamic = geometry.distance_matrix(seqs, seqs, v, v, endpoint_costs=(packed, packed), **args)
        np.testing.assert_array_equal(dynamic, fixed)
    # The first pair differs at one retained position. A fractional endpoint
    # change below half an integer cost unit must survive all the way to D.
    residue = 4
    a = alphabet.index(seqs[0][residue])
    b = alphabet.index(seqs[1][residue])
    qpos = residue - 3
    rpos = len(seqs[0]) - 5 + qpos
    packed[qpos, b] += .125
    packed[rpos, a] += .25
    out = geometry.distance_matrix(seqs, seqs, v, v, matrix="vdjam", allow_short=True,
                                   query_profiles=profiles, reference_profiles=profiles,
                                   endpoint_costs=(packed, packed))
    w = profiles[0][residue] / np.mean(profiles[0][3:-2])
    expected = 1.5 * (2*costs[a,b] + .375) * w
    assert out.dtype == np.float64
    assert out[0, 1] == pytest.approx(expected)
    assert out[1, 0] == out[0, 1]
