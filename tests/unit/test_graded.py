"""A graded query searches once and preserves each fixed-radius result."""

import polars as pl
import pytest
from seqtree import Index

from vdjmatch.api import Annotator


@pytest.mark.parametrize('weighted', [False, True])
def test_explicit_three_edit_cap_preserves_inner_balls(monkeypatch, weighted):
    from vdjmatch.match.scoring import load_vdjam
    from polars.testing import assert_frame_equal
    ann=Annotator.from_frame(pl.DataFrame({'gene':['TRB']*3,
        'cdr3':['CAAAAAAF','CAAAACCF','CACCCCCF'],'epitope':['A','A','B']}))
    matrix=load_vdjam() if weighted else None
    expected=ann.graded_candidates(['CAAAAAAF'],matrix=matrix).filter(pl.col('radius')<=3)
    original=Index.search_batch_consume;calls=[]
    def consume(self, queries, params, callback, **options):
        calls.append(params.max_total_edits)
        return original(self,queries,params,callback,**options)
    monkeypatch.setattr(Index,'search_batch_consume',consume)
    actual=ann.graded_candidates(['CAAAAAAF'],matrix=matrix,max_radius=3)
    assert_frame_equal(actual,expected,check_exact=True)
    assert calls==([1,2,3] if weighted else [3])
    for invalid in [0,6,True,3.5]:
        with pytest.raises(ValueError,match='max_radius'):
            ann.graded_candidates(['CAAAAAAF'],max_radius=invalid)


@pytest.mark.parametrize("weighted", [False, True])
@pytest.mark.parametrize("match_v,match_j,expected", [(True, False, 2), (False, True, 2), (True, True, 1)])
def test_graded_gene_predicates_equal_fixed_and_reject_sequence_only_calibration(weighted, match_v, match_j, expected):
    from vdjmatch.match.scoring import load_vdjam
    from vdjmatch.match import search_params

    ref = pl.DataFrame({"gene": ["TRB"] * 3, "cdr3": ["CASSF", "CASRF", "CASTF"],
                        "v": ["TRBV19", "TRBV5-1", "TRBV19"],
                        "j": ["TRBJ2-7", "TRBJ2-7", "TRBJ1-1"], "epitope": ["E"] * 3})
    query = pl.DataFrame({"cdr3": ["CASSF"], "v": ["TRBV19*01"],
                          "j": ["TRBJ2-7*01"], "locus": ["TRB"]})
    ann = Annotator.from_frame(ref)
    matrix = load_vdjam() if weighted else None
    got = ann.graded_candidates(query, match_v=match_v, match_j=match_j, matrix=matrix)
    for radius in range(1, 6):
        gap = 100 if weighted else 1
        params = search_params(f"{radius},{min(radius,2)},{min(radius,2)},{radius}",
                               matrix=matrix or "", gap_open=gap, gap_extend=gap)
        fixed = ann.candidates(query, scope=params, match_v=match_v, match_j=match_j,
                               score_scale=400.0 if weighted else 1.0)
        assert got.filter(pl.col("radius") == radius).drop("radius").equals(fixed)
        assert fixed["n_clonotypes"].to_list() == [expected]
        assert fixed["n_reference"].to_list() == [expected]
    with pytest.raises(ValueError, match="V/J-labelled controls"):
        ann.graded_candidates(query, match_v=match_v, match_j=match_j, matrix=matrix,
                              control=Index.build(["CASSF"]))


def test_graded_balls_equal_five_fixed_searches(monkeypatch):
    ref = pl.DataFrame({"gene": ["TRB"] * 5,
                        "cdr3": ["CAAAAAAF", "CAAAAACF", "CAAAACCF", "CAACCCCF", "CACCCCCF"],
                        "epitope": ["E"] * 5})
    ann = Annotator.from_frame(ref)
    control = Index.build(["CAAAAAAF", "CAAAACCF", "CYYYYYYF"])
    expected = [ann.candidates(["CAAAAAAF"], scope=f"{r},{min(r,2)},{min(r,2)},{r}",
                               control=control, soft_v=False) for r in range(1, 6)]
    # One target hit batch and one bounded control histogram batch.
    original = Index.search_batch_consume
    calls = []
    def batch(self, queries, params, consume, threads=0, **options):
        calls.append((len(queries), params.max_total_edits))
        return original(self, queries, params, consume, threads=threads, **options)
    monkeypatch.setattr(Index, "search_batch_consume", batch)
    got = ann.graded_candidates(["CAAAAAAF"], control=control)
    assert calls == [(1, 5)]
    for r, fixed in enumerate(expected, 1):
        row = got.filter(pl.col("radius") == r)
        assert row["n_target"].to_list() == fixed["n_target"].to_list()
        assert row["n_control"].to_list() == fixed["n_control"].to_list()
        assert row["p_enrichment"].to_list() == fixed["p_enrichment"].to_list()


def test_weighted_radius_keeps_substitution_hidden_by_cheaper_wide_gap():
    from vdjmatch.match.scoring import load_vdjam
    ann = Annotator.from_frame(pl.DataFrame({"gene": ["TRB"], "junction_aa": ["AWA"], "epitope": ["E"]}))
    hits, c = ann.graded_candidates(["ACA"], matrix=load_vdjam(), return_hits=True)
    one = hits.filter(pl.col("radius") == 1)
    assert one.height == 1 and one["n_subs"][0] == 1
    assert c.filter(pl.col("radius") == 1)["n_target"][0] == 1
    assert hits.filter(pl.col("radius") == 5)["n_ins"][0] == 1


@pytest.mark.parametrize("exclude_exact", [False, True])
def test_graded_histogram_preserves_all_fixed_control_fields(exclude_exact):
    from polars.testing import assert_frame_equal
    from vdjmatch.match.scope import search_params
    ref = pl.DataFrame({'gene': ['TRB']*4, 'cdr3': ['CASSF','CASRF','CASTF','CARRF'],
                        'epitope': ['A','A','B','B']})
    ann = Annotator.from_frame(ref)
    # Repeated model memberships and repeated query junctions retain their roles.
    control = Index.build(['CASSF','CASSF','CASRF','CYYYYF'])
    query = pl.DataFrame({'query_id':['a','b','c'], 'cdr3':['CASSF','CASSF','CARRF']})
    graded = ann.graded_candidates(query, control=control, exclude_exact=exclude_exact)
    for radius in range(1,6):
        fixed = ann.candidates(query, scope=search_params(f'{radius},{min(radius,2)},{min(radius,2)},{radius}', gap_open=1, gap_extend=1),
            control=control, exclude_exact=exclude_exact, score_scale=1.0)
        got = graded.filter(pl.col('radius')==radius).drop('radius')
        assert_frame_equal(got.sort('query_id','epitope'),fixed.sort('query_id','epitope'))


def test_bounded_observation_expansion_keeps_one_native_batch_and_all_candidates(monkeypatch):
    from polars.testing import assert_frame_equal
    from vdjmatch.api import _prepare
    from vdjmatch.match.scope import search_params
    amino='ACDEFGHIKLMNPQRSTVWY'
    sequences=['C'+amino[i%20]+amino[i//20]+'SSF' for i in range(72)]
    ref=pl.DataFrame({'gene':['TRB']*72,'cdr3':sequences,'epitope':['E'+str(i%3) for i in range(72)],'reference_id':['R'+str(i%5) for i in range(72)]})
    ann=Annotator.from_frame(ref)
    _,q=_prepare(pl.DataFrame({'query_id':['Q'+str(i) for i in range(73)],'cdr3':sequences+['CYYYYYYYYF']}))
    params=search_params('5,2,2,5',gap_open=1,gap_extend=1)
    kwargs=dict(threads=1,radii=range(1,6),exclude_exact=True,score_scale=1.0)
    _,expected=ann._evidence(q,params,**kwargs)
    original=Index.search_batch_consume;calls=[]
    def batch(self,queries,params,consume,threads=0,**options):
        calls.append(len(queries));return original(self,queries,params,consume,threads=threads,**options)
    monkeypatch.setattr(Index,'search_batch_consume',batch)
    hits,got=ann._evidence(q,params,retain_hits=False,**kwargs)
    assert hits.is_empty() and calls==[73]
    assert_frame_equal(got,expected,check_exact=True)


def test_candidate_only_requires_bounded_native_capability_before_controls(monkeypatch):
    ann=Annotator.from_frame(pl.DataFrame({'gene':['TRB'],'cdr3':['CASSF'],'epitope':['E']}))
    control=Index.build(['CASSF'])
    monkeypatch.setattr(Index,'search_batch_consume',None)
    monkeypatch.setattr(Index,'edit_histogram_batch',lambda *a,**k:pytest.fail('controls loaded before capability check'))
    with pytest.raises(RuntimeError,match='search_batch_consume'):
        ann.candidates(['CASSF'],control=control)


def test_retained_hits_keep_the_same_epitope_exclusion():
    from vdjmatch.api import _prepare
    from vdjmatch.match.scope import search_params
    ref=pl.DataFrame({'gene':['TRB','TRB'],'cdr3':['CASSF','CASRF'],'epitope':['A','B']})
    ann=Annotator.from_frame(ref)
    _,q=_prepare(['CASSF'])
    excluded=pl.DataFrame({'query_id':q['query_id'],'epitope':['A']})
    hits,candidates=ann._evidence(q,search_params('1',gap_open=1,gap_extend=1),exclude_epitopes=excluded)
    assert hits['epitope'].to_list()==['B']
    assert candidates['epitope'].to_list()==['B']


@pytest.mark.parametrize('exclude_exact',[False,True])
def test_weighted_control_histogram_equals_materialized_hit_oracle(exclude_exact):
    from polars.testing import assert_frame_equal
    from vdjmatch.api import _prepare
    from vdjmatch.match.scope import search_params
    from vdjmatch.match.scoring import load_vdjam
    from vdjmatch.aggregate.candidates import candidates as reduce_candidates
    ann=Annotator.from_frame(pl.DataFrame({'gene':['TRB']*3,'junction_aa':['ACA','AWA','AAA'],'epitope':['A','B','A']}))
    _,q=_prepare(['ACA','AWA'])
    sequences=['ACA','ACA','AWA','AAA','CCC']
    control=Index.build(sequences,'aa')
    matrix=load_vdjam()
    for radius in range(1,6):
        params=search_params(f'{radius},{min(radius,2)},{min(radius,2)},{radius}',matrix=matrix,gap_open=100,gap_extend=100)
        hits=ann._index.annotate(q,params,gene='TRB',exclude_exact=exclude_exact)
        native=control.search_batch(q['cdr3'].to_list(),params,1)
        rows=[(qid,h.n_subs+h.n_ins+h.n_dels) for qid,sequence,result in zip(q['query_id'],q['cdr3'],native) for h in result if not exclude_exact or sequences[h.ref_id]!=sequence]
        controls=pl.DataFrame(rows,schema={'query_id':q.schema['query_id'],'edits':pl.UInt32},orient='row')
        expected=reduce_candidates(hits,ann._index.records_for('TRB'),controls,control_size=len(control),score_scale=400.,exclude_exact=exclude_exact)
        got=ann.candidates(q.rename({"cdr3":"junction_aa"}),scope=params,control=control,score_scale=400.,exclude_exact=exclude_exact)
        assert_frame_equal(got,expected,check_exact=True)


def test_incompatible_histogram_engine_keeps_existing_control_adapter():
    from seqtree import SearchParams
    ann=Annotator.from_frame(pl.DataFrame({'gene':['TRB']*2,'cdr3':['CASSF','CASRF'],'epitope':['A']*2}))
    control=Index.build(['CASSF','CASRF'],'aa')
    params=SearchParams(engine='seqtrie',max_subs=1,max_total_edits=1,max_penalty=1)
    got=ann.candidates(['CASSF'],scope=params,control=control,score_scale=1.)
    assert got['n_control'].to_list()==[2]


def test_four_families_preserve_weighted_evidence_beyond_membership():
    """M3 must not collapse weighted families to their Boolean hit counts."""
    from vdjmatch.match.scoring import load_vdjam
    reference = pl.DataFrame({
        'gene': ['TRB'] * 3, 'cdr3': ['CASSF', 'CASRF', 'CASTF'],
        'v': ['TRBV19', 'TRBV5-1', 'TRBV19'],
        'j': ['TRBJ2-7'] * 3, 'epitope': ['E'] * 3,
    })
    query = pl.DataFrame({'cdr3': ['CASSF'], 'v': ['TRBV19'],
                          'j': ['TRBJ2-7'], 'locus': ['TRB']})
    ann = Annotator.from_frame(reference)
    scores = {}
    for match_v, expected_hits in [(False, 3), (True, 2)]:
        for weighted in [False, True]:
            result = ann.graded_candidates(query, max_radius=1, match_v=match_v,
                                            matrix=load_vdjam() if weighted else None)
            assert result['n_clonotypes'].to_list() == [expected_hits]
            scores[match_v, weighted] = result['ned_score'].item()
        assert scores[match_v, False] != scores[match_v, True]
    assert len(set(scores.values())) == 4


@pytest.mark.parametrize('exclude_exact', [False, True])
@pytest.mark.parametrize('match_genes', [False, True])
def test_candidate_reductions_coalesce_complete_queries_without_changing_evidence(
        monkeypatch, exclude_exact, match_genes):
    from polars.testing import assert_frame_equal
    import vdjmatch.api as api
    from vdjmatch.match.engine import VdjdbIndex

    amino = 'ACDEFGHIKLMNPQRSTVWY'
    junctions = ['CASS' + amino[i % 20] + amino[i // 20] + 'QYF' for i in range(72)]
    ref = pl.DataFrame({'gene': ['TRB'] * 72, 'cdr3': junctions,
                        'epitope': ['E' + str(i % 3) for i in range(72)],
                        'v': ['TRBV1*01'] * 72, 'j': ['TRBJ1-1*01'] * 72})
    ref = pl.concat([ref.with_columns(pl.lit(mhc).alias('mhc_a'),
                                      pl.lit(study).alias('reference_id'))
                     for mhc, study in [('B*27:02', 'R1'), ('B*27:05', 'R2'), ('B*27:05', 'R3')]])
    ann = Annotator.from_frame(ref)
    queries = pl.DataFrame({'query_id': ['Q' + str(i) for i in range(288)],
                            'cdr3': junctions * 4, 'v': ['TRBV1*02'] * 288,
                            'j': ['TRBJ1-1*01'] * 288})
    options = dict(scope='2,0,0,2', threads=1, exclude_exact=exclude_exact,
                   match_v=match_genes, match_j=match_genes,
                   control=(ref.head(4).select('cdr3', 'v', 'j') if match_genes else Index.build(junctions[:4])),
                   species='human', sequence_convention='junction')
    annotate = VdjdbIndex.annotate
    def one_query(self, *args, **kwargs):
        kwargs['chunk'] = 1
        return annotate(self, *args, **kwargs)
    with monkeypatch.context() as patch:
        patch.setattr(VdjdbIndex, 'annotate', one_query)
        expected = ann.candidates(queries, **options)

    reduce = api.reduce_candidates
    sizes = []
    def observed(hits, *args, **kwargs):
        sizes.append(hits['query_id'].n_unique())
        return reduce(hits, *args, **kwargs)
    monkeypatch.setattr(api, 'reduce_candidates', observed)
    actual = ann.candidates(queries, **options)
    assert sizes == [256, 32]
    assert_frame_equal(actual, expected, check_exact=True)
    assert set(actual['mhc_a']) == {'B*27:02', 'B*27:05'}

    # Large expanded frames are consumed immediately; the coalescing queue cannot grow.
    monkeypatch.setattr(pl.DataFrame, 'estimated_size', lambda self, *a, **k: 64 * 1024**2)
    sizes.clear()
    bounded = ann.candidates(queries, **options)
    assert len(sizes) > 1 and max(sizes) <= 32
    assert_frame_equal(bounded, expected, check_exact=True)
