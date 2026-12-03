"""PSSM density reproduces the original formula without collapsing query identity."""
import math
import pytest
from pathlib import Path
import polars as pl
from seqtree import Index
from vdjmatch.api import Annotator, _prepare
from vdjmatch.match.historical import density, germline_prior, unpaired_score, paired_score
from vdjmatch.match.regions import significance_pssm
from seqtree import SearchParams













def test_historical_density_formula_and_duplicate_queries():
    q='CASSLGQAYEQYF'; r='CASSLGRAYEQYF'
    ann=Annotator.from_frame(pl.DataFrame({'gene':['TRB','TRB'],'cdr3':[r,r],
        'v':['TRBV19','TRBV19'],'epitope':['E','E']}))
    _,queries=_prepare(pl.DataFrame({'query_id':['positive','negative'],'cdr3':[q,q],
                                   'v':['TRBV19','TRBV19'],'locus':['TRB','TRB']}))
    p=SearchParams(max_subs=5,max_ins=0,max_dels=0,max_total_edits=5,engine='seqtm')
    p.pos_matrix=significance_pssm(len(q))
    score=Index.build([r]).search(q,p)[0].score
    got=density(queries,ann._index.records_for('TRB'),Index.build([q,r]),threads=1)
    expected=math.exp(-score/400)/.5
    assert got['query_id'].to_list()==['positive','negative']
    assert all(math.isclose(x,expected) for x in got['score'])
    assert got['n_reference'].to_list()==[1,1]
    assert all(math.isclose(x,1-math.exp(-.5),rel_tol=1e-14) for x in got['p_enrichment'])


def test_target_first_controls_equal_full_cdf_and_skip_unsupported_queries():
    from vdjmatch.match.historical import control_histograms
    q='CASSLGQAYEQYF';r='CASSLGRAYEQYF';unsupported='CWWWWWWWWWWWF'
    reference=Annotator.from_frame(pl.DataFrame({'gene':['TRB'],'cdr3':[r],
        'v':['TRBV19'],'epitope':['E']}))._index.records_for('TRB')
    _,queries=_prepare(pl.DataFrame({'cdr3':[q,unsupported],'v':['TRBV19']*2,'locus':['TRB']*2}))
    index=Index.build([q,r,unsupported])
    full=control_histograms(index,[q,unsupported])
    class ObservedControl:
        calls=[]
        def __len__(self):return len(index)
        def edit_histogram_batch(self,sequences,params,threads,exclude_exact):
            self.calls.append((list(sequences),params.max_total_edits))
            return index.edit_histogram_batch(sequences,params,threads,exclude_exact)
    control=ObservedControl()
    narrow=density(queries,reference,control,pool_reference=True)
    expected=density(queries,reference,index,pool_reference=True,control_counts=full)
    assert narrow.equals(expected)
    assert control.calls==[([q],1)]


def test_shared_control_cdf_preserves_target_scores_and_batches_overlap():
    from vdjmatch.match.historical import shared_control_histograms
    q='CASSLGQAYEQYF'; r1='CASSLGRAYEQYF'; r2='CASSLGKAYEQHF'
    reference=Annotator.from_frame(pl.DataFrame({'gene':['TRB']*2,'cdr3':[r1,r2],
        'v':['TRBV19']*2,'epitope':['ONE','TWO']}))._index.records_for('TRB')
    _,queries=_prepare(pl.DataFrame({'query_id':['a','b'],'cdr3':[q,q],
                                    'v':['TRBV19']*2,'locus':['TRB']*2}))
    index=Index.build([q,r1,r2])
    class ObservedControl:
        def __init__(self): self.calls=[]
        def __len__(self): return len(index)
        def edit_histogram_batch(self,sequences,params,threads,exclude_exact):
            self.calls.append((list(sequences),params.max_total_edits))
            return index.edit_histogram_batch(sequences,params,threads,exclude_exact)
    batches=[(queries,reference.filter(pl.col('epitope')==ep)) for ep in ['ONE','TWO']]
    control=ObservedControl()
    shared=shared_control_histograms(control,batches)
    assert control.calls==[([q],2)]
    expected=pl.concat([density(queries,ref,index,pool_reference=True) for _,ref in batches])
    got=pl.concat([density(queries,ref,control,pool_reference=True,control_counts=shared) for _,ref in batches])
    assert got.equals(expected) and len(control.calls)==1
    # The general multi-target API takes the same shared path without a CLI adapter.
    observed=ObservedControl()
    assert density(queries,reference,observed).sort('epitope','query_id').equals(expected.sort('epitope','query_id'))
    assert observed.calls==[([q],2)]




def test_reference_pooling_is_explicit_and_preserves_default():
    q, r = 'CASSLGQAYEQYF', 'CASSLGRAYEQYF'
    ann = Annotator.from_frame(pl.DataFrame({'gene': ['TRB', 'TRB'], 'cdr3': [r, r],
        'v': ['TRBV19', 'TRBV19'], 'epitope': ['E', 'E'],
        'mhc_a': ['HLA-A*02', 'HLA-A*02:01']}))
    _, queries = _prepare(pl.DataFrame({'cdr3': [q], 'v': ['TRBV19'], 'locus': ['TRB']}))
    reference = ann._index.records_for('TRB')
    control = Index.build([q, r])
    separate = density(queries, reference, control)
    pooled = density(queries, reference, control, pool_reference=True)
    assert separate.height == 2 and pooled.height == 1
    assert pooled['mhc_a'].to_list() == [None]
    assert pooled['n_reference'].to_list() == [1]
    assert all(math.isclose(s, pooled['score'][0]) for s in separate['score'])
    import pytest
    with pytest.raises(ValueError, match='one epitope'):
        density(queries, reference.with_columns(pl.Series('epitope', ['E', 'F'])),
                control, pool_reference=True)


def test_original_prior_counts_raw_background_and_reference_representatives():
    queries = pl.DataFrame({'query_id': ['positive', 'negative'], 'cdr3': ['CAAF', 'CAAF'],
                            'v': ['TRBV1*02', 'TRBV1'], 'j': ['TRBJ1', 'TRBJ1']})
    reference = pl.DataFrame({'cdr3': ['CAGF', 'CAGF'], 'v': ['TRBV1', 'TRBV2'],
                              'j': ['TRBJ1', 'TRBJ2']})
    background = pl.DataFrame({'cdr3': ['CATF', 'CATF', 'CAAF'],
                               'v': ['TRBV2', 'TRBV2', 'TRBV1'],
                               'j': ['TRBJ2', 'TRBJ2', 'TRBJ1']})
    got = germline_prior(queries, reference, background)
    expected = 2 * math.log((1.5 / 31) / (1.5 / 33)) + math.log((1.5 / 31) / (3.5 / 33))
    assert got['query_id'].to_list() == ['positive', 'negative']
    assert got['n_reference'].to_list() == [1, 1]
    assert got['background_size'].to_list() == [3, 3]
    assert all(math.isclose(x, expected) for x in got['germline_lr'])
    # Alpha's original denominator is deliberately the same beta raw background.
    alpha_q = queries.with_columns(pl.lit('TRAV1').alias('v'), pl.lit('TRAJ1').alias('j'))
    alpha_r = reference.with_columns(pl.lit('TRAV1').alias('v'), pl.lit('TRAJ1').alias('j'))
    alpha = germline_prior(alpha_q, alpha_r, background, include_length=False)
    assert all(math.isclose(x, 2 * math.log((1.5 / 31) / (.5 / 33))) for x in alpha['germline_lr'])


def test_original_sparse_boundary_and_paired_average_rank_fusion():
    sparse = unpaired_score([0, 2], [1, -1], 499)
    assert math.isclose(sparse[0], math.log(1e-6) + 1)
    assert math.isclose(sparse[1], math.log(2 + 1e-6) - 1)
    assert unpaired_score([0, 2], [1, -1], 500).to_list() == [0, 2]
    assert unpaired_score([0, 2], [1, -1], pl.Series([499, 500])).to_list() == [sparse[0], 2]
    assert paired_score([0, 0, 2], [2, 0, 0], [0, 1, 2]).to_list() == [2.5, 2, 4.5]
    import pytest
    with pytest.raises(ValueError, match='finite'):
        paired_score([0], [float('nan')], [0])
    with pytest.raises(ValueError, match='aligned'):
        paired_score([0], [0, 1], [0])


def test_candidate_prior_exact_puncture_matches_physical_removal():
    queries = pl.DataFrame({'query_id': ['a', 'different_genes', 'b', 'absent'],
        'cdr3': ['CAAF', 'CAAF', 'CAGF', 'CASGF'],
        'v': ['TRBV1*02', 'TRBV2', 'TRBV2', 'TRBV1'],
        'j': ['TRBJ1', 'TRBJ2', 'TRBJ2', 'TRBJ1']})
    reference = pl.DataFrame({'cdr3': ['CAAF', 'CAAF', 'CAGF', 'CATF'],
        'v': ['TRBV1', 'TRBV2', 'TRBV2', 'TRBV1'],
        'j': ['TRBJ1', 'TRBJ2', 'TRBJ2', 'TRBJ1']})
    background = pl.DataFrame({'cdr3': ['CAAF', 'CAAF', 'CAGF', 'CASGF', 'CATF'],
        'v': ['TRBV2', 'TRBV1', 'TRBV1', 'TRBV1', 'TRBV2'],
        'j': ['TRBJ2', 'TRBJ1', 'TRBJ1', 'TRBJ1', 'TRBJ2']})
    for length in [False, True]:
        got = germline_prior(queries, reference, background,
            include_length=length, exclude_exact=True)
        for i, row in enumerate(queries.iter_rows(named=True)):
            expected = germline_prior(queries.slice(i, 1),
                reference.filter(pl.col('cdr3') != row['cdr3']),
                background.filter(pl.col('cdr3') != row['cdr3']), include_length=length)
            assert got.row(i) == expected.row(0)
    empty = germline_prior(queries.head(1), reference.head(2), background.head(2), exclude_exact=True)
    assert empty['n_reference'].to_list() == [0]
    assert empty['background_size'].to_list() == [0]
    assert empty['germline_lr'].to_list() == [None]


def test_candidate_density_population_puncture_matches_physical_removal():
    q, r = 'CASSLGQAYEQYF', 'CASSLGRAYEQYF'
    reference = Annotator.from_frame(pl.DataFrame({'gene': ['TRB']*3,
        'cdr3': [q, q, r], 'v': ['TRBV19']*3, 'epitope': ['E']*3}))._index.records_for('TRB')
    _, queries = _prepare(pl.DataFrame({'query_id': ['a', 'b'], 'cdr3': [q, r],
        'v': ['TRBV19']*2, 'locus': ['TRB']*2}))
    controls = [q, q, r]
    index = Index.build(controls)
    class BatchedControl:
        def __len__(self):return len(index)
        def edit_histogram_batch(self,*args):return index.edit_histogram_batch(*args)
        def ref_seqs(self):raise AssertionError('do not expand the whole control population per target')
    got = density(queries, reference, BatchedControl(), puncture_populations=True)
    for i, s in enumerate([q, r]):
        expected = density(queries.slice(i, 1), reference.filter(pl.col('cdr3') != s),
            Index.build([x for x in controls if x != s]))
        assert got.drop('estimator').row(i) == expected.drop('estimator').row(0)
    empty = density(queries.head(1), reference.filter(pl.col('cdr3') == q),
        Index.build([q]), puncture_populations=True)
    assert empty['n_reference'].to_list() == empty['control_size'].to_list() == [0]
    assert empty['score'].to_list() == empty['p_enrichment'].to_list() == [None]








def _paired_cli_inputs(tmp_path):
    import polars as pl
    alpha, alpha_mut = 'CAVRDSNYQLIW', 'CAVRDTNYQLIW'
    beta, beta_mut = 'CASSLGQAYEQYF', 'CASSLGRAYEQYF'
    sample, reference, control, alpha_control, prior, prefix = [tmp_path/n for n in
        ('pairs.tsv','r.tsv','c.tsv','ca.tsv','prior.tsv','out')]
    raw=pl.DataFrame({'query_id':['a1','b1','a2','b2','a3','a4','b4'],
        'clone_id':['one','one','two','two','missing','invalid','invalid'],
        'junction_aa':[alpha,beta_mut,alpha_mut,beta,alpha,'CAXF',beta_mut],
        'locus':['TRA','TRB','TRA','TRB','TRA','TRA','TRB'],
        'v_call':['TRAV1','TRBV19','TRAV1','TRBV19','TRAV1','TRAV1','TRBV19'],
        'j_call':['TRAJ1','TRBJ1-1','TRAJ1','TRBJ1-1','TRAJ1','TRAJ1','TRBJ1-1'],
        'species':['human']*7,'epitope':['E']*7,'mhc_a':['HLA-A*02']*7,
        'mhc_b':['B2M']*7,'mhc_class':['MHCI']*7,'binder':[1,1,0,0,1,1,1]})
    raw.write_csv(sample,separator='\t')
    pl.DataFrame({'cdr3':[alpha,beta], 'gene':['TRA','TRB'], 'v':['TRAV1','TRBV19'],
        'j':['TRAJ1','TRBJ1-1'],'species':['HomoSapiens']*2,'epitope':['E']*2,
        'mhc_a':['HLA-A*02:01']*2,'mhc_b':['B2M']*2,'mhc_class':['MHCI']*2}).write_csv(reference,separator='\t')
    pl.DataFrame({'junction_aa':[beta,beta_mut]}).write_csv(control,separator='\t')
    pl.DataFrame({'junction_aa':[alpha,alpha_mut]}).write_csv(alpha_control,separator='\t')
    pl.DataFrame({'cdr3':[beta,beta_mut,beta_mut],'v':['TRBV19']*3,'j':['TRBJ1-1']*3}).write_csv(prior,separator='\t')
    args=['historical-density',str(sample),'--vdjdb',str(reference),'--locus','paired',
          '--targets-from-sample','--control',str(control),'--alpha-control',str(alpha_control),
          '--germline-background',str(prior),'--output-prefix',str(prefix)]
    return raw,sample,prefix,args



















def test_original_blosum_kernel_is_self_normalised_likelihood():
    from seqtree import SubstitutionMatrix
    from vdjmatch.match.regions import significance_weights
    q, r = 'CASSLGQAYEQYF', 'CASSLAQAYEQYF'
    matrix = SubstitutionMatrix.blosum62()
    weights = [max(1, round(100*w))/100 for w in significance_weights(len(q))]
    def similarity(x, y):
        return sum(w*matrix.similarity(a,b) for w,a,b in zip(weights,x,y))
    params = SearchParams(max_subs=5,max_ins=0,max_dels=0,max_total_edits=5,engine='seqtm')
    params.pos_matrix = significance_pssm(len(q))
    hit = Index.build([r], 'aa').search_batch([q], params, 1)[0][0]
    centred = similarity(q,r)-(similarity(q,q)+similarity(r,r))/2
    assert hit.score == pytest.approx(-200*centred)
    log_normalised_lr = math.log(2)*centred/2
    assert math.exp(-hit.score/400) == pytest.approx(math.exp(log_normalised_lr/math.log(2)))


def test_original_likelihood_scale_preserves_single_order_and_pair_identity():
    density_values=[0.,2.,10.];priors=[1.,-1.,.5]
    sparse=unpaired_score(density_values,priors,499)
    assert unpaired_score(density_values,priors,499,log_scale=True).equals(sparse)
    dense=unpaired_score(density_values,priors,500,log_scale=True)
    assert dense.to_list()==pytest.approx([math.log(x+1e-6) for x in density_values])
    assert dense.rank().equals(unpaired_score(density_values,priors,500).rank())
    mixed=unpaired_score(density_values,priors,pl.Series([499,500,500]),log_scale=True)
    assert mixed.to_list()==pytest.approx([sparse[0],dense[1],dense[2]])
    pair=unpaired_score([2.,0.],[.5,-.5],499,log_scale=True)+unpaired_score([3.,1.],[0.,0.],500,log_scale=True)
    assert pair[0]==pytest.approx(math.log(2+1e-6)+math.log(3+1e-6)+.5)
    # Unlike a cohort rank, the same receptor's log evidence is unchanged by another query.
    extended=unpaired_score([2.,0.,100.],[.5,-.5,10.],499,log_scale=True)+unpaired_score([3.,1.,100.],[0.,0.,0.],500,log_scale=True)
    assert extended.head(2).equals(pair)














def test_density_exports_punctured_reduction_without_another_neighbour_search(monkeypatch):
    from vdjmatch.match import historical
    q,r='CASSLGQAYEQYF','CASSLGRAYEQYF'
    reference=Annotator.from_frame(pl.DataFrame({'gene':['TRB']*2,'cdr3':[q,r],
        'v':['TRBV19']*2,'epitope':['E']*2}))._index.records_for('TRB')
    _,queries=_prepare(pl.DataFrame({'query_id':['q','r'],'cdr3':[q,r],
        'v':['TRBV19']*2,'locus':['TRB']*2}))
    control=Index.build([q,q,r])
    fixed=density(queries,reference,control)
    punctured=density(queries,reference,control,puncture_populations=True)
    calls=[];native=historical._density_neighbours
    def spy(*args,**kwargs):
        calls.append(1);return native(*args,**kwargs)
    monkeypatch.setattr(historical,'_density_neighbours',spy)
    both=density(queries,reference,control,export_punctured=True)
    assert len(calls)==1
    assert both.select(fixed.columns).equals(fixed)
    for field in ('score','n_reference','control_size'):
        assert both['punctured_'+field].to_list()==punctured[field].to_list()




@pytest.mark.parametrize('exclude_exact', [False, True])
@pytest.mark.parametrize('include_length', [False, True])
def test_weighted_event_prior_matches_explicit_event_rows(exclude_exact, include_length):
    from vdjmatch.match.historical import germline_prior
    background = pl.DataFrame({'cdr3': ['CASSF', 'CATF', 'CASSF'],
        'v': ['TRBV1', 'TRBV2', 'TRBV3'], 'j': ['TRBJ1-1', 'TRBJ2-1', 'TRBJ1-1'],
        'event_weight': [2, 3, 4]})
    expanded = background[[0, 0, 1, 1, 1, 2, 2, 2, 2]].drop('event_weight')
    reference = background.select('cdr3', 'v', 'j').with_columns(pl.lit(999).alias('event_weight'))
    query = pl.DataFrame({'query_id': [1, 2, 3], 'cdr3': ['CASSF', 'CAAF', 'CATF'],
        'v': ['TRBV1', 'TRBV2', 'TRBV2'], 'j': ['TRBJ1-1', 'TRBJ2-1', 'TRBJ2-1']})
    expected = germline_prior(query, reference, expanded, exclude_exact=exclude_exact, include_length=include_length)
    actual = germline_prior(query, reference, background, exclude_exact=exclude_exact, include_length=include_length)
    assert actual.equals(expected)


