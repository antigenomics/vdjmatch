"""The manuscript sorted contrast preserves original gene calls and source labels."""
import importlib.util
import gzip
from pathlib import Path
import polars as pl
import pytest


def test_original_sorted_source_is_not_replaced_by_mirror(tmp_path):
    spec=importlib.util.spec_from_file_location('accuracy_example',Path(__file__).resolve().parents[2]/'examples/accuracy.py')
    module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module)
    airr=tmp_path/'vdjmatch/airr';airr.mkdir(parents=True)
    for number,labels in [(1,['NLVPMVATV']*2),(2,['LLWNGPMAV','LLLGIGILV'])]:
        frame=pl.DataFrame({'junction_aa':['CASSIRSSYEQYF','CASSIRSSYDQYF'],
            'v_call':['TRBV19']*2,'j_call':['TRBJ2-7']*2,'binder':[1,0] if number==1 else [1,1],
            'epitope':labels,'species':['human']*2,
            'mhc_a':['HLA-A*02']*2,'mhc_b':['B2M']*2,'mhc_class':['MHCI']*2})
        with gzip.open(airr/f'dataset_{number}_TRB.tsv.gz','wt') as stream:
            stream.write(frame.write_csv(separator='\t'))
    source=tmp_path/'sorted.tsv'
    pl.DataFrame({'cdr3':['CASSIRSSYEQYF','CASSIRSSYDQYF'],'v.segm':['TRBV20-1','TRBV7-9'],
        'j.segm':['TRBJ2-7']*2,'antigen.epitope':['LLWNGPMAV','LLLGIGILV']}).write_csv(source,separator='\t')
    raw=module.prepare(tmp_path,source)
    contrast=raw.filter(pl.col('input_origin')=='original-sorted-source')
    assert 'cdr3' not in raw.columns and 'source_cdr3' in raw.columns
    assert raw.height==6 and raw['query_id'].n_unique()==6
    assert raw['locus'].to_list()==['TRB']*6
    from vdjmatch.io import read_rearrangement
    assembled=tmp_path/'assembled.tsv';raw.write_csv(assembled,separator='\t')
    normalized=read_rearrangement(assembled,source='airr')
    assert normalized.height==6 and normalized['locus'].to_list()==['TRB']*6
    assert contrast['v_call'].to_list()==['TRBV20-1','TRBV7-9']
    assert contrast['source_epitope'].to_list()==['LLWNGPMAV','LLLGIGILV']
    assert contrast['epitope'].to_list()==['LLWNGPMAV']*2
    assert contrast['positive'].to_list()==[1,0] and contrast['binder'].to_list()==[1,1]
    assert contrast['task'].str.contains('original V calls').all()
    pl.read_csv(source,separator='\t').with_columns(pl.lit('OTHER').alias('antigen.epitope')).write_csv(source,separator='\t')
    with pytest.raises(ValueError,match='no rows are silently removed'): module.prepare(tmp_path,source)


@pytest.mark.parametrize('one_ranked', [False, True])
def test_accuracy_reports_missing_method_without_fabricating_ranks(tmp_path, monkeypatch, one_ranked):
    import sys
    from types import SimpleNamespace

    pytest.importorskip('matplotlib').use('Agg')
    pytest.importorskip('sklearn')
    spec = importlib.util.spec_from_file_location(
        'accuracy_example', Path(__file__).resolve().parents[2] / 'examples/accuracy.py')
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    samples = tmp_path / 'vdjmatch/airr'
    samples.mkdir(parents=True)
    for number in (1, 2):
        (samples / f'dataset_{number}_TRB.tsv.gz').touch()
    ref = tmp_path / 'ref.tsv'
    ref.touch()
    queries = pl.DataFrame({
        'query_id': [0, 1, 2, 3],
        'task': ['NLVPMVATV sorted positive / negative'] * 2 + ['LLW / LLL synthetic'] * 2,
        'positive': [1, 0, 1, 0], 'source_epitope': ['P', 'P', 'Q', 'R'],
        'epitope': ['P', 'P', 'Q', 'Q'], 'mhc_a': ['A'] * 4, 'mhc_b': ['B'] * 4,
        'mhc_class': ['MHCI'] * 4, 'junction_aa': ['CASAF', 'CASRF', 'CASPF', 'CASTF'],
        'v_call': ['TRBV19'] * 4, 'j_call': ['TRBJ1-1'] * 4,
    })
    monkeypatch.setattr(module, 'prepare', lambda *args: queries)
    keys = ['query_id', 'epitope', 'mhc_a', 'mhc_b', 'mhc_class']

    def write_scores(command, log, *, timeout):
        prefix = Path(command[command.index('--output-prefix') + 1])
        values = [2., None, None, None] if one_ranked and prefix.name == 'stem4' else [None] * 4
        suffix, column = ('scores', 'likelihood_score') if prefix.name == 'original' else (
            'enrichment', 'kernel_score')
        queries.select(keys).with_columns(pl.Series(column, values, dtype=pl.Float64)).write_csv(
            prefix.with_suffix(f'.{suffix}.tsv'), separator='\t')
        return {'seconds': 0.0}

    monkeypatch.setitem(sys.modules, 'profile_cli', SimpleNamespace(profile=write_scores))
    for name in ('POLARS_MAX_THREADS', 'OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS',
                 'MKL_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS', 'MPLBACKEND'):
        monkeypatch.setenv(name, 'Agg' if name == 'MPLBACKEND' else '1')
    output = tmp_path / 'out'
    assert module.main(['--benchmark', str(tmp_path), '--reference', str(ref),
                        '--germline-background', str(ref), '--output', str(output)]) == 0
    summary = pl.read_csv(output / 'accuracy.tsv', separator='\t')
    assert summary.filter(pl.col('status') == 'no_finite_scores').select(
        'observations', 'missing_scores', 'ROC_AUC', 'average_precision').rows() == [(2, 2, None, None)] * (6 - one_ranked)
    ranked = summary.filter(pl.col('status') == 'ranked')
    assert ranked.select('method', 'missing_scores', 'ROC_AUC', 'average_precision').rows() == (
        [('stem4', 1, 1., 1.)] if one_ranked else [])
    cases = pl.read_csv(output / 'rank-cases.tsv', separator='\t')
    assert cases.height == 12 and cases['ranking_score'].null_count() == 12 - 2 * one_ranked
    counts = pl.read_csv(output / 'operating-counts.tsv', separator='\t')
    assert counts['method'].unique().to_list() == (['stem4'] if one_ranked else [])
    assert (output / 'sorted-populations.pdf').is_file()
