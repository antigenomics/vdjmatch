"""Static endpoint rows recover the frozen scoring geometry on matched junctions."""
import inspect

import numpy as np
import pytest
from seqtree import amino_acids, gapblock

from vdjmatch.cli.score import _endpoint_penalties
from vdjmatch.match import geometry
from vdjmatch.match.scoring import STANDARD_RESIDUES


@pytest.mark.skipif("query_penalties" not in inspect.signature(gapblock.score_matrix).parameters,
                    reason="requires seqtree endpoint-penalty support")
def test_static_rows_preserve_geometry_with_and_without_position_weights():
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
    for weights in (None, profiles):
        args = dict(matrix="vdjam", allow_short=True, query_profiles=weights, reference_profiles=weights)
        fixed = geometry.distance_matrix(seqs, seqs, v, v, **args)
        dynamic = geometry.distance_matrix(seqs, seqs, v, v, endpoint_costs=(packed, packed), **args)
        np.testing.assert_array_equal(dynamic, fixed)
