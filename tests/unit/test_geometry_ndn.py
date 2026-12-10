"""Fixed boundary-weight hypothesis, independent of learned rival coefficients."""
from pathlib import Path
import polars as pl
import pytest
from vdjmatch.match.geometry import total_distance_count_batch


def test_fixed_ndn_weights_and_validation():
    from conftest import native_per_input_geometry
    if not native_per_input_geometry():
        with pytest.raises(RuntimeError,match='native per-input'):
            total_distance_count_batch(['CASSLGQAYEQYF'],['CASSAGQAYEQYF'],['TRBV19*01'],['TRBV19*01'],[[2400]],
                position_weighting='ndn',query_boundaries=[(4,9)],reference_boundaries=[(4,9)])
        return
    q=['CASSLGQAYEQYF']
    r=['AASSLGQAYEQYF','CASSAGQAYEQYF','CASSLGQAYEQAF']
    v=['TRBV19*01']
    kw=dict(position_weighting='ndn',query_boundaries=[(4,9)],reference_boundaries=[(4,9)]*3)
    # One equal-length substitution each, with unchanged V loops: a flank position carries
    # weight10 and an NDN position weight100, both over the sixfold CDR3 term, so a
    # substitution of cost c contributes 60c in a flank and 600c inside the NDN. The costs
    # are read off the deployed table rather than assumed equal.
    from vdjmatch.match.geometry import _substitution_costs, amino_acids
    symbols=amino_acids();costs=_substitution_costs()
    cost=lambda a,b:int(costs[symbols.index(a),symbols.index(b)])
    flank0,ndn1,flank2=60*cost('C','A'),600*cost('L','A'),60*cost('Y','A')
    # The anchor substitution is a cysteine exchange and so carries the table ceiling; the
    # ordering of the three is incidental, what the weighting claims is the tenfold factor
    # between a flank and the NDN, so the cuts are taken in whatever order they fall.
    assert flank2<flank0<ndn1
    low,mid,high=sorted((flank0,ndn1,flank2))
    assert total_distance_count_batch(q,r,v,v*3,[[low-1,low,mid,high-1,high]],**kw)==[[0,1,2,2,3]]
    # Unavailable boundary uses100 throughout, never a fabricated flank/core split.
    # Every position now carries weight100, so the three references sit at 600 times their
    # own substitution cost: nothing below the cheapest, all three at the dearest.
    uniform=[600*cost(a,'A') for a in 'CLY']
    assert total_distance_count_batch(q,r,v,v*3,[[min(uniform)-1,max(uniform)]],
        position_weighting='ndn',query_boundaries=[None],reference_boundaries=[None]*3)==[[0,3]]
    for bounds in ([(9,4)],[(0,14)],[],[(True,9)]):
        with pytest.raises((ValueError,TypeError)):
            total_distance_count_batch(q,r,v,v*3,[[2400]],position_weighting='ndn',
                query_boundaries=bounds,reference_boundaries=[(4,9)]*3)


def test_boundary_annotation_preserves_identity_and_conflicts(monkeypatch):
    from vdjmatch.match.regions import annotate_ndn_boundaries
    arda=pytest.importorskip("arda.cdr3fix")
    def markup(frame,**kw):
        assert frame.height==1 and kw['max_replace']==0
        return pl.DataFrame({'cdr3_repaired':frame['cdr3'],'v_end':[4],'j_start':[9],
            'v_call':frame['_allele'],'j_call':frame['_j']})
    monkeypatch.setattr(arda,'markup_batch',markup)
    seq='CASSLGQAYEQYF'
    frame=pl.DataFrame({'cdr3':[seq]*4,'_allele':['TRBV19*01']*4,
        'j':['TRBJ2-7*01','TRBJ2-7*01','TRBJ1-1*01','TRBJ1-1*01']})
    # Contradictory J calls on one junction/V key never choose a first call.
    result=annotate_ndn_boundaries(frame,species='human')
    assert result.height==4 and result['boundary_status'].to_list()==['conflicting_j_uniform']*4
    clean=annotate_ndn_boundaries(frame.head(2),species='human')
    assert clean['v_end'].to_list()==[4,4] and clean['j_start'].to_list()==[9,9]
    assert clean['boundary_status'].to_list()==['annotated']*2
    equivalent=frame.head(2).with_columns(pl.Series('j',['TRBJ2-7','TRBJ2-7*01']))
    assert annotate_ndn_boundaries(equivalent,species='human')['boundary_status'].to_list()==['annotated']*2


@pytest.mark.parametrize('v_end,j_start', [(None, 9), (4, None), (None, None)])
def test_null_boundaries_use_uniform_fallback(monkeypatch, v_end, j_start):
    from vdjmatch.match.regions import annotate_ndn_boundaries
    arda = pytest.importorskip('arda.cdr3fix')
    frame = pl.DataFrame({'cdr3': ['CASSLGQAYEQYF'], '_allele': ['TRBV19*01'],
                          'j': ['TRBJ2-7*01']})
    def markup(rows, **kwargs):
        return rows.select(pl.col('cdr3').alias('cdr3_repaired'),
                           pl.col('_allele').alias('v_call'), pl.col('_j').alias('j_call')) \
            .with_columns(pl.lit(v_end, dtype=pl.Int64).alias('v_end'),
                          pl.lit(j_start, dtype=pl.Int64).alias('j_start'))
    monkeypatch.setattr(arda, 'markup_batch', markup)
    result = annotate_ndn_boundaries(frame, species='human')
    assert result['boundary_status'].to_list() == ['unavailable_uniform']
    assert result['v_end'].to_list() == result['j_start'].to_list() == [None]


