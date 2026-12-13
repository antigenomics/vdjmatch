"""Actual sparse CDR3 retrieval must retain every full-distance radius neighbour."""
import numpy as np
import pytest
from vdjmatch.match.geometry import distance_matrix,shortlist_audit_batch

def test_default_shortlist_radius_uses_selected_matrix(monkeypatch):
    from functools import wraps
    from vdjmatch.match import geometry
    captured=[]
    @wraps(geometry.gapblock.group_audit_batch)
    def capture(q,r,bounds,**options):
        captured.append(bounds)
        return [],[],[]
    monkeypatch.setattr(geometry.gapblock,'group_audit_batch',capture)
    monkeypatch.setattr(geometry,'_total_distance_options',lambda *a,**k: (['synthetic'],[],{}))
    for matrix in ('vdjam','blosum62'):
        scale=geometry.distance_units(geometry._substitution_costs('full',matrix))[0]
        shortlist_audit_batch([],[],[],[],matrix=matrix)
        assert captured[-1]==[int(22.5*scale*200)]

def test_actual_shortlist_matches_dense_radius_and_puncture():
    q=['CASSLGQAYEQYF','CASSLGQAPAYEQYF'];r=['CASSLGQAYEQYF','CASSAGQAYEQYF','CASSLGQAPAYEQYF']
    qv=['TRBV19*01']*2;rv=['TRBV7-9*01','TRBV19*01','TRBV7-9*01']
    full,cdr3=distance_matrix(q,r,qv,rv,return_cdr3=True,ctrim=3)
    for excluded in [False,True]:
        for radius in [0,12,90]:
            a=shortlist_audit_batch(q,r,qv,rv,radius=radius,ctrim=3,exclude_exact=excluded)
            eligible=np.array(q)[:,None]!=np.array(r)[None,:] if excluded else np.ones(full.shape,dtype=bool)
            shortlisted=(cdr3<=radius)&eligible;retained=(full<=radius)&eligible
            assert a['cdr3_shortlist_keys']==shortlisted.sum(axis=1).tolist()
            assert a['post_v_radius_keys']==retained.sum(axis=1).tolist()
            for i,nearest in enumerate(a['nearest_within_shortlist_distance']):
                assert nearest==(float(full[i,shortlisted[i]].min()) if shortlisted[i].any() else None)


def test_shortlist_parallel_results_equal(monkeypatch):
    from vdjmatch.match import geometry
    q=['CASSLGQAYEQYF']*2;r=['CASSAGQAYEQYF'];qv=['TRBV19*01']*2;rv=['TRBV7-9*01']
    def forbidden(*args, **kwargs):
        pytest.fail("the audit must never materialize sparse hits")
    monkeypatch.setattr(geometry.gapblock, 'ball_batch', forbidden)
    serial=shortlist_audit_batch(q,r,qv,rv,threads=1)
    parallel=shortlist_audit_batch(q,r,qv,rv,threads=2)
    for key in ['cdr3_shortlist_keys','post_v_radius_keys','nearest_within_shortlist_distance']:
        assert serial[key]==parallel[key]
    assert serial['route'] == 'native_streaming'
    assert serial['projected_sparse_payload_bytes'] == 0


@pytest.mark.parametrize("name", ["group_audit_batch", "_gapblock_group_audit_batch"])
def test_shortlist_requires_actual_native_geometry(monkeypatch, name):
    from vdjmatch.match import geometry
    monkeypatch.delattr(geometry.gapblock, name)
    with pytest.raises(RuntimeError, match='Python/native positional'):
        shortlist_audit_batch(['CASSLGQAYEQYF'], ['CASSAGQAYEQYF'], ['TRBV19*01'], ['TRBV7-9*01'])
