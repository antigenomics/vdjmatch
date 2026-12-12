"""CLI budgets resolve allocation before dispatch, without running searches."""
import argparse
import os
from unittest.mock import patch

import pytest

from vdjmatch.cli.__main__ import main


@pytest.mark.parametrize('arguments', [
    ['annotate', 'sample.tsv'],
    ['evalue', 'sample.tsv', '--target', 'ref.tsv', '--control', 'ctrl.tsv', '--output', 'out'],
    ['evidence', 'sample.tsv', '--vdjdb', 'ref.tsv', '--locus', 'TRB', '--output-prefix', 'out'],
    ['search', 'sample.tsv', '--reference', 'ref.tsv', '--sequence-col', 'junction_aa', '--output-prefix', 'out'],
    ['match', 'sample.tsv'], ['index'], ['update'],
    ['reference-rule-scores', '--vdjdb', 'ref.tsv', '--locus', 'TRB', '--output-prefix', 'out'],
    ['paired-evidence-order', 'pairs.tsv', '--output', 'out.tsv'],
    ['reference-structure', '--vdjdb', 'ref.tsv', '--locus', 'TRB', '--output-prefix', 'out'],
    ['bet', 'sample.tsv', '--vdjdb', 'ref.tsv', '--control', 'control.tsv', '--output-prefix', 'out'],
])
def test_cli_allocation_budget(arguments):
    original = argparse.ArgumentParser.parse_args
    observed = []

    def parse(parser, *args, **kwargs):
        options = original(parser, *args, **kwargs)
        options.func = lambda options: observed.append((options.threads, os.environ['POLARS_MAX_THREADS'])) or 0
        return options

    with patch('vdjtools.cores.available_cores', return_value=3), patch(
            'vdjtools.cores.physical_cores', return_value=2), patch.object(
            argparse.ArgumentParser, 'parse_args', parse), patch.dict(os.environ, POLARS_MAX_THREADS='1'):
        assert main(arguments) == 0
        assert main(arguments + ['--threads', '0']) == 0
        assert main(arguments + ['--threads', '4']) == 0
        assert observed == [(2, '1'), (2, '1'), (3, '1')]
        with pytest.raises(SystemExit) as error:
            main(arguments + ['--threads', '-1'])
        assert error.value.code == 2
        assert os.environ['POLARS_MAX_THREADS'] == '1'


def test_match_config_threads_and_initialized_pool(tmp_path):
    config = tmp_path / 'config.json'
    config.write_text('{"threads": 2}')
    original = argparse.ArgumentParser.parse_args
    observed = []

    def parse(parser, *args, **kwargs):
        options = original(parser, *args, **kwargs)
        options.func = lambda options: observed.append(options.threads) or 0
        return options

    import polars as pl
    with patch('vdjtools.cores.available_cores', return_value=3), patch(
            'vdjtools.cores.physical_cores', return_value=2), patch.object(
            argparse.ArgumentParser, 'parse_args', parse), patch.dict(os.environ, POLARS_MAX_THREADS='1'):
        assert main(['match', '--config', str(config), 'sample.tsv']) == 0
        assert observed == [2]
        with patch.object(pl, 'thread_pool_size', return_value=3), pytest.raises(SystemExit) as error:
            main(['match', '--threads', '2', 'sample.tsv'])
        assert error.value.code == 2
        assert observed == [2]
        assert os.environ['POLARS_MAX_THREADS'] == '1'


@pytest.mark.parametrize('null,expected', [('reference','3'),('repertoire','1')])
def test_repertoire_table_budget_is_parallel_only_for_reference_null(null,expected):
    original=argparse.ArgumentParser.parse_args
    observed=[]
    def parse(parser,*args,**kwargs):
        options=original(parser,*args,**kwargs)
        options.func=lambda a: observed.append(os.environ['POLARS_MAX_THREADS']) or 0
        return options
    with patch('vdjtools.cores.available_cores',return_value=3), patch.object(
            argparse.ArgumentParser,'parse_args',parse), patch.dict(os.environ,POLARS_MAX_THREADS='3'):
        assert main(['bet','unused','--vdjdb','unused','--control','unused',
                     '--output-prefix','unused','--threads','3','--null',null])==0
    assert observed==[expected]


@pytest.mark.parametrize("argv", [
    ["annotate", "sample.tsv", "--control", "ctrl.tsv"],
    ["annotate", "sample.tsv", "--radius", "3"],
    ["cluster", "--edges", "edges.tsv", "--population", "keys.tsv", "--output", "clusters.tsv",
     "--score-matrix", "vdjam"],
])
def test_parser_rejects_options_the_handler_cannot_apply(argv, capsys):
    from vdjmatch.cli.__main__ import build_parser

    with pytest.raises(SystemExit):
        build_parser().parse_args(argv)
    assert "unrecognized arguments" in capsys.readouterr().err
