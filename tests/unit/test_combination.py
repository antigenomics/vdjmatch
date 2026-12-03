"""Global evidence formula convergence, monotonicity and missing dispositions."""
import numpy as np
import polars as pl
import pytest
from vdjmatch.aggregate.combination import fit_evidence_combination,combine_evidence,fixed_evidence_combination


def test_combination_fit_and_frozen_prediction():
    rng=np.random.default_rng(14);n=300
    l=rng.normal(size=n);r=rng.exponential(size=n);m=rng.uniform(size=n)
    q=pl.DataFrame({'likelihood_score':l,'conditional_rank_score':r,'motif_score':m,
        'reference_coverage':rng.uniform(size=n),'knee_shape':rng.uniform(size=n),
        'knee_radius_ratio':rng.uniform(size=n),'original_support':rng.uniform(size=n),'paired':np.arange(n)%2==0})
    y=(l+np.log1p(r)+m+rng.normal(scale=.7,size=n)>1).astype(int)
    model=fit_evidence_combination(q,y)
    score=combine_evidence(q,model)
    assert np.isfinite(score).all()
    assert score[y==1].mean()>score[y==0].mean()
    for c in ('likelihood_score','conditional_rank_score'):
        stronger=q.with_columns((pl.col(c)+1).alias(c))
        assert np.all(combine_evidence(stronger,model)>=score-1e-12)
    unsupported=q.head(1).with_columns(pl.lit(None,dtype=pl.Float64).alias(c)
        for c in ('likelihood_score','conditional_rank_score'))
    assert np.isnan(combine_evidence(unsupported,model)[0])
    bad=q.with_columns(pl.lit(2).alias('knee_shape'))
    with pytest.raises(ValueError,match=r'\[0,1\]'):combine_evidence(bad,model)




def test_fixed_formula_dense_sparse_and_missing():
    frame=pl.DataFrame({'likelihood_score':[2.,2.,None,2.,None],
        'conditional_rank_score':[4.,4.,4.,None,None],
        'reference_coverage':[1.]*5,'knee_shape':[1.]*5,'knee_radius_ratio':[0.]*5,
        'original_support':[1.,0.,1.,0.,0.],'paired':[True]*5})
    actual=fixed_evidence_combination(frame)
    np.testing.assert_allclose(actual[:4],[2.,2.+np.log(4),np.log(4),2.])
    assert np.isnan(actual[-1])
    # At fixed reference structure the original term always retains unit weight.
    stronger=frame.with_columns((pl.col('likelihood_score')+3).alias('likelihood_score'))
    np.testing.assert_allclose(fixed_evidence_combination(stronger)[[0,1,3]]-actual[[0,1,3]],3.)






def test_structure_conditioned_selection_has_no_query_support_switch():
    """The same component evidence and repertoire must produce the same score."""
    from vdjmatch.aggregate.combination import null_normalized_evidence
    context=dict(species='human',locus='TRA',epitope='E',mhc_a='A*02:01',mhc_b='B2M',mhc_class='MHCI')
    q=pl.DataFrame([dict(query_id=str(i),likelihood_score=-30.,conditional_rank_score=10.,
        original_support=float(i),reference_coverage=1.,knee_shape=1.,knee_radius_ratio=0.,**context)
        for i in range(2)])
    nulls=pl.DataFrame([dict(query_id=str(i),likelihood_score=float(i),conditional_rank_score=float(i+1),
        outcome='null',null_source='reference',**context) for i in range(9)])
    dense=null_normalized_evidence(q,nulls,structure_conditioned=True)
    np.testing.assert_allclose(dense['normalized_score'].to_numpy(),[0.,0.])
    assert null_normalized_evidence(q.drop('original_support'),nulls,structure_conditioned=True)['normalized_score'].equals(dense['normalized_score'])
    sparse=null_normalized_evidence(q.with_columns(pl.lit(0.).alias('reference_coverage')),
                                    nulls,structure_conditioned=True)
    np.testing.assert_allclose(sparse['normalized_score'].to_numpy(),np.log(10))


