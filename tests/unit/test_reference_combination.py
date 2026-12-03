"""Exact graph-partition mixture and matched three-channel sum checks."""
import numpy as np
import polars as pl
import pytest

from vdjmatch.aggregate.reference_combination import (
    graph_mixture_weights, _component_colour_squares, combine_reference_evidence)


def test_graph_law_and_articulation_puncture_are_exact():
    reference = pl.DataFrame({'group_id': [0] * 5 + [1],
        'cdr3': ['CAAF', 'CCAF', 'CCCF', 'CAAFF', 'CAAF', 'CWWF'],
        'v': ['TRBV1'] * 6})
    full, punctures = graph_mixture_weights(reference, threads=1)
    assert full['source_records'].to_list() == [5, 1]
    assert full['clonotype_keys'].to_list() == [4, 1]
    np.testing.assert_allclose(full.select('original_weight', 'gapblock_weight', 'stem4_weight').row(0), [.625, .375, 0])
    bridge = punctures.filter((pl.col('group_id') == 0) & (pl.col('excluded_junction') == 'CCAF'))
    np.testing.assert_allclose(bridge.select('original_weight', 'gapblock_weight', 'stem4_weight').row(0), [3/9, 4/9, 2/9])
    assert bridge['components'].item() == 3
    assert punctures.filter((pl.col('group_id') == 0) & (pl.col('excluded_junction') == 'CAAF'))['source_records'].item() == 3
    singleton = punctures.filter(pl.col('group_id') == 1)
    assert singleton['original_weight'].item() is None
    assert singleton['weight_status'].item() == 'empty_reference'
    reversed_full, reversed_punctures = graph_mixture_weights(reference.reverse(), threads=1)
    assert full.equals(reversed_full) and punctures.equals(reversed_punctures)


def test_coloured_punctures_match_direct_fragment_oracle():
    edges = [(0, 1), (1, 2), (1, 3), (3, 4)]
    colours = np.array([[1, 1], [1, 0], [0, 1], [1, 1], [1, 0], [0, 1]], dtype=np.int64)
    full, punctures = _component_colour_squares(6, edges, colours)
    def oracle(removed):
        pending = set(range(6)) - {removed}
        total = 0
        while pending:
            component = {pending.pop()}
            stack = list(component)
            while stack:
                u = stack.pop()
                for a, b in edges:
                    v = b if a == u else a if b == u else None
                    if v in pending:
                        pending.remove(v)
                        component.add(v)
                        stack.append(v)
            mass = colours[list(component)].sum(axis=0)
            total += mass @ mass
        return total
    assert full == oracle(None)
    assert punctures.tolist() == [oracle(i) for i in range(6)]


def test_actual_normalization_and_missing_component_no_redistribution():
    context = dict(species='human', locus='TRB', epitope='E', mhc_a='A', mhc_b=None, mhc_class='MHCI')
    frame = pl.DataFrame([dict(query_id=str(i), group_id=0, original_score=o, gapblock_score=g, stem4_score=s, **context)
        for i, (o, g, s) in enumerate([(3.0, 30.0, 300.0), (None, 30.0, None), (None, None, None)])])
    null = pl.DataFrame([dict(query_id=str(i), original_score=float(i), gapblock_score=float(i * 10),
        stem4_score=float(i * 100), outcome='null', null_source='raw-control', **context) for i in range(3)])
    weights = pl.DataFrame({'group_id': [0], 'original_weight': [0.75], 'gapblock_weight': [0.25], 'stem4_weight': [0.0]})
    result = combine_reference_evidence(frame, null, weights)
    np.testing.assert_allclose(result['normalized_score'].head(2), [np.log(4), 0.25 * np.log(4)])
    assert result['normalized_score'][2] is None
    assert result['query_id'].to_list() == ['0', '1', '2']
    assert all(c in result.columns for c in ['contribution_original', 'contribution_gapblock', 'contribution_stem4'])
    with pytest.raises(ValueError, match='missing reference weights'):
        combine_reference_evidence(frame, null, weights.with_columns(pl.lit(1).alias('group_id')))


def test_structure_cli_exports_mixture_weights_for_unmodeled_v_once(tmp_path, monkeypatch):
    from vdjmatch.cli.__main__ import main
    from vdjmatch import cluster
    reference = tmp_path / 'reference.tsv'
    pl.DataFrame({'cdr3': ['CASSLGQETQYF', 'CASSIGQETQYF'], 'v': ['TRBV999', 'TRBV1'],
        'j': ['TRBJ1-1'] * 2, 'gene': ['TRB'] * 2, 'species': ['HomoSapiens'] * 2,
        'epitope': ['E'] * 2, 'mhc_a': ['HLA-A*02:01'] * 2, 'mhc_b': ['B2M'] * 2,
        'mhc_class': ['MHCI'] * 2}).write_csv(reference, separator='\t')
    calls = []
    original = cluster.overlap
    def spy(*args, **kwargs):
        calls.append(len(args[0]))
        return original(*args, **kwargs)
    monkeypatch.setattr(cluster, 'overlap', spy)
    prefix = tmp_path / 'weights'
    assert main(['reference-structure', '--vdjdb', str(reference), '--species', 'human', '--locus', 'TRB',
        '--reference-population', 'all-valid', '--threads', '1', '--output-prefix', str(prefix)]) == 0
    full = pl.read_csv(str(prefix) + '.structures.tsv', separator='\t')
    assert not (tmp_path / 'weights.punctures.tsv').exists()
    assert calls == [2]
    assert full['junctions'].item() == 2
    assert full['v_geometry_imputed_records'].item() == 1
    assert full['unavailable_records'].item() == 0
    assert full['mixture_junctions'].item() == 2
    assert full['hamming_junctions'].item() == 2
    degrees = pl.read_csv(str(prefix) + '.degrees.tsv', separator='\t')
    assert degrees.select('degree', 'junction_count').rows() == [(1, 2)]
    assert sum(full.select('original_weight', 'gapblock_weight', 'stem4_weight').row(0)) == 1
    assert full['source_observations'].item() == 2






def test_full_only_graph_path_matches_legacy_full_without_puncture_outputs():
    from vdjmatch.aggregate.structure import graph_profiles, composition
    reference = pl.DataFrame({'group_id': [0] * 4,
        'cdr3': ['CAAF', 'CCAF', 'CCCF', 'CAAFF'], 'v': ['TRBV1'] * 3 + ['TRBV2']})
    old_full, _ = graph_mixture_weights(reference)
    full, diagnostics = graph_mixture_weights(reference, include_punctures=False)
    assert full.equals(old_full) and diagnostics.is_empty()
    old_graph, _ = graph_profiles(3, [(0, 1), (1, 2)])
    graph, diagnostics = graph_profiles(3, [(0, 1), (1, 2)], include_punctures=False)
    assert graph == old_graph and diagnostics == []
    records = reference.with_columns(pl.col('v').alias('_allele'))
    junctions = records.select('cdr3').unique().sort('cdr3')
    old_usage, _ = composition(records, junctions)
    usage, diagnostics = composition(records, junctions, include_punctures=False)
    assert usage == old_usage and diagnostics == []
    colours = np.ones((3, 1), dtype=np.int64)
    total, removed = _component_colour_squares(3, [(0, 1), (1, 2)], colours, include_punctures=False)
    assert total == 9 and removed is None
