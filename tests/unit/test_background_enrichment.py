"""Same-predicate count enrichment and gene-control provenance contracts."""
import polars as pl
import pytest
from vdjmatch.cli.__main__ import main
from vdjmatch.evalue.control import raw_gene_background


def test_gene_control_population_ignores_j_conflicts_but_preserves_consensus_inputs(tmp_path):
    path=tmp_path/'control.tsv'
    pl.DataFrame({'junction_aa':['CASSLGQAYEQYF']*3,'v_call':['TRBV19']*3,
                  'j_call':['TRBJ1-1','TRBJ2-1','TRBJ1-1']}).write_csv(path,separator='\t')
    keys,report=raw_gene_background(path,include_j=True)
    assert sorted(keys['j'].to_list())==['TRBJ1-1','TRBJ2-1']
    assert report['unique_keys']==report['population_size']==1
    draws,report=raw_gene_background(path,include_j=True,deduplicate=False)
    assert draws.height==report['population_size']==3 and report['unique_keys']==1


def test_gene_controls_keep_distinct_v_keys_and_report_unavailable(tmp_path):
    p=tmp_path/'b.tsv'
    pl.DataFrame({'junction_aa':['CASSLGQAYEQYF']*5+['INVALID!'],
        'v_call':['TRBV19','TRBV19*01','TRBV7-9','TRBV19,TRBV7-9',None,'TRBV19']}).write_csv(p,separator='\t')
    keys,report=raw_gene_background(p)
    assert keys.height==2 and report['eligible_rows']==3
    assert report['excluded_gene_rows']==2 and report['excluded_sequence_rows']==1
    assert report['source_rows']==6 and report['unique_keys']==2
    pl.DataFrame({'cdr3_aa':['CASSLGQAYEQYF'],'v_call':['TRBV19']}).write_csv(p,separator='\t')
    assert raw_gene_background(p)[0].height == 1
    pl.DataFrame({'cdr3_aa':['ASSLGQAYEQY'],'v_call':['TRBV19']}).write_csv(p,separator='\t')
    with pytest.raises(ValueError,match='junction_aa'):
        raw_gene_background(p)


def test_gene_controls_filter_declared_metadata_before_shared_gene_resolution(tmp_path):
    p=tmp_path/'mixed.tsv'
    pl.DataFrame({'junction_aa':['CASSLGQAYEQYF']*5,'v_call':['TRBV19']*5,
                  'species':['HomoSapiens','mouse','human',None,'unknown'],
                  'locus':['TRB','TRB','TRA','TRB','TRB']}).write_csv(p,separator='\t')
    keys,report=raw_gene_background(p)
    assert keys.height==report['eligible_rows']==1
    assert report['excluded_metadata_rows']==4




def test_background_options_reject_undefined_joint_and_ignored_controls():
    base=['neighbours','missing','--vdjdb','missing','--output-prefix','out']
    for flags in (['--locus','paired','--targets-from-sample','--background','real','--control','b'],
                  ['--locus','TRB','--control','b'],
                  ['--locus','TRB','--background','real','--targets-from-sample']):
        with pytest.raises(SystemExit) as error:main(base+flags)
        assert error.value.code==2




@pytest.mark.parametrize('flags',[['--radius','0','--background','vdjdb-other','--targets-from-sample'],[]])
def test_linear_rejects_zero_radius_or_missing_background(flags):
    with pytest.raises(SystemExit):
        main(['neighbours','missing','--vdjdb','missing','--locus','TRB',
              '--neighbour-weighting','linear','--output-prefix','out',*flags])




