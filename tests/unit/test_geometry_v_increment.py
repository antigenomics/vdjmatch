"""Fixed CDR3 versus CDR3+V contrast, with identical eligibility and puncturing."""
import numpy as np
import pytest
from vdjmatch.match.geometry import distance_matrix,total_distance_count_batch,paired_distance_matrix,paired_total_distance_mass_batch


def test_v_increment_matches_dense_components_and_linked_counts():
    q=['CASSLGQAYEQYF'];r=['CASSAGQAYEQYF','CASSLGQAPAYEQYF'];qv=['TRBV19*01'];rv=['TRBV7-9*01']*2
    full,cdr3=distance_matrix(q,r,qv,rv,return_cdr3=True)
    assert np.all(full>cdr3)
    assert np.array_equal(distance_matrix(q,r,qv,rv,v_loop_weight=0),cdr3)
    limits=[0,*sorted(set((200*cdr3).ravel().tolist()+(200*full).ravel().tolist()))]
    for weight,expected in [(0,cdr3),(1,full)]:
        count,mass=total_distance_count_batch(q,r,qv,rv,[limits],v_loop_weight=weight,linear_mass=True)
        assert count==[[(200*expected[0]<=t).sum() for t in limits]]
        assert mass==[[np.maximum(0,t-200*expected[0]).sum() for t in limits]]
    alpha=['CAVRDSNYQLIW'];av=['TRAV12-2*01'];arv=['TRAV21*01']*2
    pair=paired_distance_matrix(alpha,q,alpha*2,r,av,qv,arv,rv,v_loop_weight=0)
    counts,mass=paired_total_distance_mass_batch(alpha,q,alpha*2,r,av,qv,arv,rv,[limits],v_loop_weight=0)
    assert counts==[[(200*pair[0]<=t).sum() for t in limits]]
    assert mass==[[np.maximum(0,t-200*pair[0]).sum() for t in limits]]
    # Native exact puncturing remains full junction based, even when V differs.
    assert total_distance_count_batch(q,q,qv,rv[:1],[[0]],v_loop_weight=0,exclude_exact=True)==[[0]]
    for invalid in [True,.5,2,-1]:
        with pytest.raises(ValueError,match='v_loop_weight'):
            total_distance_count_batch(q,r,qv,rv,[[0]],v_loop_weight=invalid)
    with pytest.raises(ValueError,match='unknown human V'):
        distance_matrix(q,r,['unknown'],rv,v_loop_weight=0)




def test_double_cdr12_uses_full_cost_plus_one_cdr12_table():
    from vdjmatch.match.geometry import precompute_v_loop_distances

    full, cdr12, doubled = [
        precompute_v_loop_distances(matrix='blosum62', v_regions=regions)
        for regions in ('cdr12plus', 'cdr12', 'double-cdr12')
    ]
    for locus in ('TRA', 'TRB'):
        alleles, expected = full['tables'][locus]
        assert np.array_equal(alleles, doubled['tables'][locus][0])
        assert np.array_equal(doubled['tables'][locus][1], expected + cdr12['tables'][locus][1])
        assert not doubled['tables'][locus][1].flags.writeable

    inputs = (['CASSLGQAYEQYF'], ['CASSAGQAYEQYF'], ['TRBV19*01'], ['TRBV7-9*01'])
    original = distance_matrix(*inputs, matrix='blosum62')
    regional, junction = distance_matrix(*inputs, matrix='blosum62', v_regions='cdr12', return_cdr3=True)
    new = distance_matrix(*inputs, matrix='blosum62', v_regions='double-cdr12')
    assert (regional > junction).all()
    np.testing.assert_array_equal(new, original + regional - junction)
