"""Static endpoint rows recover the frozen scoring geometry on matched junctions."""

import numpy as np
import pytest
from seqtree import amino_acids, gapblock

from vdjmatch.runner.scoring import _endpoint_penalties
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


def test_continuous_germline_costs_share_the_junction_ceiling_and_keep_contact_precision():
    from seqtree import SubstitutionMatrix
    from vdjmatch.match.scoring import load_vdjam_penalties

    context = geometry.precompute_v_loop_distances(species='human', matrix='vdjam',
        v_regions='cdr12-fmu', continuous_vdjam=True)
    alphabet = amino_acids()
    costs = context['loop_costs']
    canonical = [alphabet.index(aa) for aa in STANDARD_RESIDUES]
    np.testing.assert_array_equal(context['costs'][np.ix_(canonical, canonical)], load_vdjam_penalties())
    blosum = SubstitutionMatrix.blosum62()
    expected = np.array([[blosum.penalty(a, b) for b in STANDARD_RESIDUES] for a in STANDARD_RESIDUES])
    assert expected.max() == 26
    scale = context['distance_units'][0]
    np.testing.assert_allclose(costs[np.ix_(canonical, canonical)] / scale, expected / 26)
    assert not costs.flags.writeable
    model = {'a': {'cdr1': 'AC', 'cdr2':'', 'cdr25':''},
             'b': {'cdr1': 'CA', 'cdr2':'', 'cdr25':''}}
    grouped, _ = geometry._v_loop_groups(['a','b'], model, costs, column_weights=[1/3,1])
    assert grouped.dtype == np.float64
    assert grouped[0,1] == pytest.approx((4/3)*costs[alphabet.index('A'),alphabet.index('C')])
    for _, values in context['tables'].values():
        assert values.dtype == np.float64
        assert np.any(values != np.rint(values))


@pytest.mark.parametrize("species", ["human", "mouse"])
@pytest.mark.parametrize("regions", ["cdr12", "cdr12plus"])
def test_v_tables_use_aligned_blosum_on_each_templated_position(species, regions):
    from seqtree import SubstitutionMatrix
    from vdjmatch.match.score_rule import deployed_scale

    context = geometry.precompute_v_loop_distances(species=species, v_regions=regions, continuous_vdjam=True)
    blosum = SubstitutionMatrix.blosum62()
    fields = ("cdr1", "cdr2", "cdr25") if regions == "cdr12plus" else ("cdr1", "cdr2")
    for alleles, table in context["tables"].values():
        rows = [context["model"][key] for key in alleles]
        expected = [sum(blosum.penalty(a, b) for field in fields
                        for a, b in zip(rows[0][field], row[field], strict=True)
                        if a in STANDARD_RESIDUES and b in STANDARD_RESIDUES) for row in rows]
        np.testing.assert_allclose(table[0] * deployed_scale(context), np.array(expected) * (4 / 26))
