"""Run-local legacy V priors retain directed ratios and historical scores."""
from difflib import SequenceMatcher

import polars as pl
from seqtree import Index

from vdjmatch.match import vgene
from vdjmatch.match.regions import gene_family


def test_directed_table_matches_scalar_semantics_and_missing_calls():
    queries=['A*01','B',None,'UNKNOWN']
    refs=['A*02','B','','OTHER','UNKNOWN*03']
    loops={'A':'tide','B':'diet'}
    table=vgene.precompute_v_similarities(queries,refs,loops=loops)
    assert table[('A','B')] != table[('B','A')]
    for q in queries:
        for r in refs:
            q,r=gene_family(q),gene_family(r)
            expected=1.0 if q==r else (SequenceMatcher(None,loops[q],loops[r]).ratio()
                if q in loops and r in loops else 0.0)
            assert table[(q,r)]==expected
    assert table[('','')]==1
    assert table[('UNKNOWN','UNKNOWN')]==1
    actual=vgene.precompute_v_similarities(['TRBV5-1','TRBV19','UNKNOWN',None],
                                          ['TRBV5-8','TRBV19*02','UNKNOWN',''])
    assert all(value==vgene.vsim(q,r) for (q,r),value in actual.items())


def test_soft_v_uses_symmetric_aligned_blosum_and_retains_identical_loops():
    import math
    from seqtree import SubstitutionMatrix
    from vdjmatch.match.v_loop_model import load_v_loops

    pairs = pl.DataFrame({"_qv": ["TRBV19", "TRBV2", "TRBV19"], "_dv": ["TRBV2", "TRBV19", "TRBV19*01"]})
    weights = vgene.soft_v_weights(pairs)
    model = load_v_loops()
    matrix = SubstitutionMatrix.blosum62()
    distance = sum(matrix.penalty(a, b) for loop in ("cdr1", "cdr2", "cdr25")
                   for a, b in zip(model["TRBV19*01"][loop], model["TRBV2*01"][loop]) if a != "." and b != ".")
    assert math.isclose(weights[0], math.exp(-distance / 26))
    assert weights[0] == weights[1] and weights[2] == 1


def test_density_and_extension_reuse_exact_scalar_table(monkeypatch):
    from vdjmatch.match import historical
    from vdjmatch.replay import pssm
    q='CASSLGQAYEQYF'
    refs=pl.DataFrame({'cdr3':[q[:-2]+'AF',q[:6]+'A'+q[6:]],
        'v':['TRBV19','TRBV5-1'], 'epitope':['E','E'],
        'mhc_a':['HLA-A*02:01']*2,'mhc_b':['B2M']*2,'mhc_class':['MHCI']*2})
    queries=pl.DataFrame({'query_id':['q','duplicate','missing'],'cdr3':[q]*3,'v':['TRBV19','TRBV19*02',None]})
    control=Index.build([q,refs['cdr3'][0],refs['cdr3'][1]])
    expected_density=historical.density(queries,refs,control)
    expected_extension=pssm.historical_pssm_extension(queries,refs,control)
    table={(gene_family(qv),gene_family(rv)):vgene.vsim(qv,rv)
           for qv in queries['v'] for rv in refs['v']}
    def forbidden(*args,**kwargs):
        raise AssertionError('supplied table must avoid V-ratio recomputation')
    monkeypatch.setattr(historical,'precompute_v_similarities',forbidden)
    monkeypatch.setattr(vgene,'precompute_v_similarities',forbidden)
    assert historical.density(queries,refs,control,v_similarities=table).equals(expected_density)
    assert pssm.historical_pssm_extension(queries,refs,control,v_similarities=table).equals(expected_extension)




def test_soft_v_and_junction_share_scale_and_temperature():
    import math
    from vdjmatch.api import Annotator
    from vdjmatch.match.scoring import load_vdjam

    ref = pl.DataFrame({"gene": ["TRB"], "v": ["TRBV2"], "cdr3": ["CASSIRSSYEQYF"],
                        "species": ["HomoSapiens"], "epitope": ["E"]})
    ann = Annotator.from_frame(ref)
    query = pl.DataFrame({"junction_aa": ["CASSIRSSYEQYF"]*3, "v_call": ["TRBV19", "TRBV19*99", None],
                          "locus": ["TRB"]*3})
    for matrix, scale in [(None, 1), (load_vdjam(), 1453 / 400)]:
        def scores(enabled):
            return ann.graded_candidates(query, matrix=matrix, max_radius=1,
                                         soft_v=enabled).sort("query_id")["ned_score"].to_list()
        assert scores(False) == [1.0]*3
        assert all(math.isclose(score, math.exp(-191 * scale / 26)) for score in scores(True))
