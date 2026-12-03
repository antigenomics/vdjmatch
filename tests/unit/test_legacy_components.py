"""Synthetic oracle for the owning held-out components, without scientific reruns."""
import bisect
import math
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
import polars as pl
import pytest
from seqtree import Index, SearchParams
from vdjmatch.evalue import first_hit
from vdjmatch.match import vgene
from vdjmatch.match.historical import legacy_components
from vdjmatch.match.regions import gene_family, significance_pssm


# The three reference formulas, transcribed. They used to be extracted by `ast` from
# bench/holdout_features.py and bench/hardcase.py, which were removed on 3 December 2026
# with the rest of the research scratch; the oracle is the formula, not the file it was
# read out of, so it lives here now and the test keeps pinning the shipped scalars.
SOFTV_BETA, PSSM_SCALE = .25, 400.


def ned_sim(rec):
    """Size-invariant neighbour density per epitope: the baseline argmax score."""
    sim = defaultdict(float)
    cs = rec["ctrl"]
    for ps, ed, he, hv in rec["hits"]:
        w = 1.0 if vgene.gene_family(rec["v"]) == vgene.gene_family(hv) else SOFTV_BETA * vgene.vsim(rec["v"], hv)
        if w > 0:
            sim[he] += w * math.exp(-ps / PSSM_SCALE) / (bisect.bisect_right(cs, ed) + 1)
    return sim


def vj_logodds(ref_col, bg_col):
    """log P(gene|ref) / P(gene|background), Laplace-smoothed."""
    r, b = Counter(ref_col), Counter(bg_col)
    nr, nb = sum(r.values()) + len(r), sum(b.values()) + len(b)
    return {g: np.log(((r[g] + 1) / nr) / ((b[g] + 1) / nb)) for g in set(r) | set(b)}


def len_logodds(ref_len, bg_len):
    """The same Laplace log-odds over junction lengths."""
    rr, bb = Counter(ref_len), Counter(bg_len)
    nr, nb = sum(rr.values()) + len(rr), sum(bb.values()) + len(bb)
    return {L: math.log(((rr[L] + 1) / nr) / ((bb[L] + 1) / nb)) for L in set(rr) | set(bb)}


def inputs():
    alphabet='ACDEFGHIKLMNPQRSTVWY'
    seqs=['CASSL'+a+'GQAYEQYF' for a in alphabet]
    reference=pl.DataFrame({'cdr3':seqs+['CASSL'+a+'GQAYEQHF' for a in alphabet],
        'v':['TRBV19*01']*20+['TRBV7-9*01']*20,'j':['TRBJ1-1*01']*20+['TRBJ2-7*01']*20,
        'epitope':['A']*20+['B']*20})
    reference=pl.concat([reference,reference.head(1).with_columns(pl.lit('CONFLICT').alias('epitope'))])
    queries=pl.DataFrame({'query_id':['a','b','c','d'],'cdr3':[seqs[0],seqs[0], 'CASSLGQAYEQYF','CWWWWWWWWWWWWF'],
        'v':['TRBV19*02','TRBV7-9','UNKNOWN','TRBV19'],
        'j':['TRBJ1-1*02','TRBJ2-7','UNKNOWN','TRBJ1-1']})
    background=pl.DataFrame({'cdr3':seqs[:3]+['CASSLGQAYEQYF'],
        'v':['TRBV19','TRBV7-9','TRBV7-9','TRBV19'],
        'j':['TRBJ2-7','TRBJ2-7','TRBJ1-1','TRBJ1-1']})
    control=Index.build(background['cdr3'].to_list(),'aa')
    return queries,reference,control,background


def test_native_components_match_extracted_owning_scalar_formulas():
    q,r,ctrl,bg=inputs()
    actual=legacy_components(q,r,ctrl,bg)
    r=r.unique('cdr3',keep='first',maintain_order=True)
    assert actual['epitope'].unique().sort().to_list()==['A','B']
    rs=r['cdr3'].to_list(); seqs=q['cdr3'].unique(maintain_order=True).to_list()
    idx=Index.build(rs,'aa')
    hs={}
    for length in {len(s) for s in seqs}:
        batch=[s for s in seqs if len(s)==length]
        p=SearchParams(max_subs=5,max_ins=0,max_dels=0,max_total_edits=5,engine='seqtm')
        p.pos_matrix=significance_pssm(length)
        hs.update(zip(batch,idx.search_batch(batch,p,1)))
    th,cc=first_hit.scan(idx,r['epitope'].to_list(),ctrl,seqs,params=first_hit.scope(5,2,2),threads=1,exclude_exact=True)
    target,controls=dict(zip(seqs,th)),dict(zip(seqs,cc))
    ned=ned_sim
    odds=vj_logodds
    lens=len_logodds
    for query in q.iter_rows(named=True):
        seq=query['cdr3']
        rec={'v':query['v'],'ctrl':controls[seq], 'hits':[(h.score,h.n_subs,r['epitope'][h.ref_id],r['v'][h.ref_id])
            for h in hs[seq] if rs[h.ref_id]!=seq]}
        expected=ned(rec)
        for e in ['A','B']:
            row=actual.filter((pl.col('query_id')==query['query_id'])&(pl.col('epitope')==e)).row(0,named=True)
            ref=r.filter(pl.col('epitope')==e)
            assert row['ned_score']==expected.get(e,0.)
            for name,col in [('v_logodds','v'),('j_logodds','j')]:
                oracle=odds([gene_family(v) for v in ref[col]],[gene_family(v) for v in bg[col]])
                assert row[name]==oracle.get(gene_family(query[col]),0.)
            assert row['length_logodds']==lens([len(s) for s in ref['cdr3']],[len(s) for s in bg['cdr3']]).get(len(seq),0.)
            near=[h for h in target[seq] if 0<h[0]<=1]
            gate=first_hit.pvalue(near,controls[seq],r.height,len(ctrl))
            assert row['first_hit_p_enrichment']==gate['p_enrichment']
            assert row['first_hit_E']==gate['E']
            assert row['first_hit_gate']==(gate['p_enrichment']<.001)
            assert row['reference_union_size']==40


def test_missing_model_and_empty_queries_are_explicit():
    q,r,c,b=inputs()
    small=r.filter(pl.col('epitope')=='A').head(2)
    out=legacy_components(q,small,c,b)
    assert out['feature_model_available'].to_list()==[False]*4
    assert out['v_logodds'].null_count()==4
    empty=legacy_components(q.head(0),r,c,b)
    assert empty.height==0 and 'ned_score' in empty.columns




def test_first_hit_rule_of_three_and_legacy_rejects_alternate_parameters(tmp_path):
    from vdjmatch.cli.__main__ import main
    q,r,_,bg=inputs()
    control=Index.build(['CWWWWWWWWWWWWF'],'aa')
    out=legacy_components(q.head(1),r,control,bg)
    assert out['first_hit_n_control'].to_list()==[0,0]
    assert out['first_hit_E'].to_list()==[120.,120.]
    args=['historical-density',str(tmp_path/'missing'),'--vdjdb',str(tmp_path/'missingref'),
          '--locus','TRB','--legacy-components','--germline-background',str(tmp_path/'bg'),
          '--puncture-populations','--output-prefix',str(tmp_path/'out')]
    with pytest.raises(SystemExit) as error:main(args)
    assert error.value.code==2
