"""Full-junction total-distance counts, independent dense and weighted geometry oracles."""
import numpy as np
import pytest
from vdjmatch.match import geometry


@pytest.mark.parametrize('species,genes',[
 ('human',['TRBV19*01','TRBV7-9*01','TRBV5-1*01','TRBV20-1*01']),
 ('mouse',['TRAV1*01','TRAV2*01','TRAV4D-2*01','TRAV5-2*01']),
])
@pytest.mark.parametrize('ctrim',[2,3])
def test_counts_equal_dense_distance(species,genes,ctrim):
    q=['CTSKGMKF','CPNKNINGEEPQLCF','CGNKELKNMHITGNARHAGFF','CSTNRTCCVAFAATHEDQYMWMNQTSYRWF']
    r=q+[q[0],q[0][:-3]+'A'+q[0][-2:]];rv=genes+[genes[0],genes[0]]
    scores=geometry.distance_matrix(q,r,genes,rv,species=species,ctrim=ctrim)
    cuts=[0,12,25,50,100,400,25,-1];thresholds=[[v*200 for v in cuts] for _ in q]
    for threads in (1,4):
        for excluded in (False,True):
            out=geometry.total_distance_count_batch(q,r,genes,rv,thresholds,species=species,ctrim=ctrim,threads=threads,exclude_exact=excluded)
            assert out==[[sum(scores[i,j]<=v and not(excluded and q[i]==r[j]) for j in range(len(r))) for v in cuts] for i in range(len(q))]


def test_full_identity_same_cores_v_offsets_and_aliases():
    q='CASSLGQAYEQYF';r='A'+q[1:]
    opts=dict(query_v=['TRBV19*01'],reference_v=['TRBV19*01','TRBV19*01','TRBV7-9*01'])
    # This test is about identity, V offsets and aliasing, not about a radius, so the upper
    # cut is the representable range rather than a multiple tuned to whichever table is
    # deployed: a thousand residue ceilings used to clear the cross-V distance by a hair and
    # silently stopped doing so when the ceiling moved. Native groups start at 2**28.
    wide=2**27
    assert geometry.total_distance_count_batch([q],[q,r,r],thresholds=[[0,wide]],exclude_exact=True,**opts)==[[1,2]]
    assert geometry.total_distance_count_batch([q],[q],['TRBV19*01'],['TRBV7-9*01'],[[0]],exclude_exact=False)==[[0]]
    # Resolve physical aliases on both axes through the existing model resolver.
    assert geometry.total_distance_count_batch([q],[r],['TRAV14'],['TRAV14/DV4*01'],[[0]])==[[1]]


def weighted_pair(q,r,ctrim):
    from vdjmatch.match.regions import significance_weights
    from vdjmatch.match.geometry import _substitution_costs, amino_acids
    symbols=amino_acids();costs=_substitution_costs()
    longer,shorter=(q,r) if len(q)>=len(r) else (r,q)
    n=len(shorter);delta=len(longer)-n
    weights=[max(1,round(100*w)) for w in significance_weights(len(longer))]
    def sub(a,c):return 0 if a==c else int(costs[symbols.index(a),symbols.index(c)])
    if not delta:return sum(6*sub(a,c)*w for a,c,w in zip(q,r,weights))
    low,high=5,n-5
    while low>high:low-=1;high+=1
    return 600*geometry.distance_units()[0]*delta+min(sum(6*sub(shorter[j],longer[j if j<i else j+delta])*weights[j if j<i else j+delta] for j in range(n)) for i in range(low,high+1))


def test_significance_weighted_exhaustive_oracle():
    ctrim=2
    q=['CASSLGQAYEQYF','CASSLGQAPAYEQYF','CTSKGMKF']
    r=q+['AASSLGQAYEQYF','CASSLGRAYEQYF'];qv=['TRBV19*01']*3;rv=qv+['TRBV19*01','TRBV7-9*01']
    loops=[int(geometry.distance_matrix([q[0]],[q[0]],[qv[0]],[v])[0,0])*200 for v in rv]
    scores=np.array([[weighted_pair(a,b,ctrim)+loops[j] for j,b in enumerate(r)] for a in q])
    unit=geometry.distance_units()[0]
    thresholds=[[-1,0,250*unit,750*unit,2500*unit,*scores[i].tolist()] for i in range(len(q))]
    for threads in (1,4):
        got=geometry.total_distance_count_batch(q,r,qv,rv,thresholds,ctrim=ctrim,threads=threads,position_weighting='significance',exclude_exact=True)
        assert got==[[sum(a!=b and scores[i,j]<=v for j,b in enumerate(r)) for v in thresholds[i]] for i,a in enumerate(q)]


@pytest.mark.parametrize('kwargs',[{'ctrim':4},{'position_weighting':'fitted'},{'threads':0},{'ctrim':3,'position_weighting':'significance'}])
def test_count_invalid_geometry(kwargs):
    with pytest.raises(ValueError):geometry.total_distance_count_batch(['CASSLGQAYEQYF'],['CASSLGQAYEQYF'],['TRBV19'],['TRBV19'],[[0]],**kwargs)


def test_count_empty_axes_and_input_disposition():
    q='CASSLGQAYEQYF';v='TRBV19*01'
    assert geometry.total_distance_count_batch([],[],[],[],[])==[]
    assert geometry.total_distance_count_batch([q],[],[v],[],[[0,100]])==[[0,0]]
    assert geometry.total_distance_count_batch([],[q],[],[v],[])==[]
    with pytest.raises(ValueError,match='unknown human V'):
        geometry.total_distance_count_batch([q],[q],[None],[v],[[0]])
    with pytest.raises(ValueError,match='one locus'):
        geometry.total_distance_count_batch([q],[q],[v],['TRAV1-1'],[[0]])
    with pytest.raises(ValueError,match='requires a V call'):
        geometry.total_distance_count_batch([q],[q],[],[v],[[0]])
    with pytest.raises(ValueError,match='threshold'):
        geometry.total_distance_count_batch([q],[q],[v],[v],[[0.5]])


def test_count_capability_gate(monkeypatch):
    monkeypatch.setattr(geometry.gapblock,'count_batch',lambda queries,refs,thresholds:None)
    with pytest.raises(RuntimeError,match='group_distances'):
        geometry.total_distance_count_batch([],[],[],[],[])


def test_linear_mass_is_dense_taper_with_boundary_and_full_identity():
    q=['CASSLGQAYEQYF','CASSLGRAYEQYF']
    r=q+['AASSLGQAYEQYF','CASSLGQAPAYEQYF']
    qv=['TRBV19']*2;rv=['TRBV19','TRBV19','TRBV7-9','TRBV19']
    scores=200*geometry.distance_matrix(q,r,qv,rv,ctrim=3)
    cuts=[[18000,0,1800,1800,-1] for _ in q]
    for threads in (1,4):
        got,mass=geometry.total_distance_count_batch(q,r,qv,rv,cuts,ctrim=3,
            threads=threads,exclude_exact=True,linear_mass=True)
        assert got==[[sum(a!=b and scores[i,j]<=R for j,b in enumerate(r)) for R in cuts[i]] for i,a in enumerate(q)]
        assert mass==[[sum(max(0,int(R)-int(scores[i,j])) for j,b in enumerate(r) if a!=b) for R in cuts[i]] for i,a in enumerate(q)]


@pytest.mark.parametrize('ctrim',[2,3])
def test_linked_mass_equals_dense_sum_and_not_marginal_product(ctrim):
    a='CASSLGQAYEQYF';b='CASSLGRAYEQYF';c='CASSLGQAPAYEQYF'
    qa=[a,b];qb=[a,c];ra=[a,a,b,c];rb=[a,b,a,c]
    qva=['TRAV1-1']*2;qvb=['TRBV19']*2;rva=['TRAV1-1','TRAV1-2','TRAV1-1','TRAV1-1'];rvb=['TRBV19']*4
    d=200*geometry.paired_distance_matrix(qa,qb,ra,rb,qva,qvb,rva,rvb,ctrim=ctrim)
    cuts=[[18000,0,1800,-1,18000]]*2
    for threads in (1,4):
        counts,mass=geometry.paired_total_distance_mass_batch(qa,qb,ra,rb,qva,qvb,rva,rvb,cuts,
            ctrim=ctrim,exclude_exact=True,threads=threads)
        eligible=[[not(qa[i]==ra[j] and qb[i]==rb[j]) for j in range(len(ra))] for i in range(len(qa))]
        assert counts==[[sum(eligible[i][j] and d[i,j]<=R for j in range(len(ra))) for R in cuts[i]] for i in range(len(qa))]
        assert mass==[[sum(max(0,int(R)-int(d[i,j])) for j in range(len(ra)) if eligible[i][j]) for R in cuts[i]] for i in range(len(qa))]
    with pytest.raises(ValueError,match='alpha/beta locus'):
        geometry.paired_total_distance_mass_batch([a],[a],[a],[a],['TRBV19'],['TRAV1-1'],['TRBV19'],['TRAV1-1'],[[18000]])
