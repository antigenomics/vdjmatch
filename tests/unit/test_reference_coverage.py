"""Small independent graph/occurrence and finite-sample Chao checks."""
import math
import numpy as np
import polars as pl
import pytest


def test_coverage_keeps_occurrences_and_distinguishes_unseen_mass_from_types():
    from vdjmatch.aggregate.reference_coverage import abundance_coverage
    summary, curve = abundance_coverage([1, 1, 2, 4], nboot=5, seed=7, threads=1)
    assert summary['observations'] == 8 and summary['observed_taxa'] == 4
    assert summary['singletons'] == 2 and summary['doubletons'] == 1
    assert summary['estimated_taxa'] == pytest.approx(4 + 7/8 * 4/2)
    assert summary['coverage'] == pytest.approx(1 - 2/8 * 7/8)
    assert summary['unseen_mass'] == pytest.approx(1 - summary['coverage'])
    assert summary['unseen_type_fraction'] == pytest.approx(1 - 4/summary['estimated_taxa'])
    assert summary['entropy_nats'] == pytest.approx(-sum(p*math.log(p) for p in [1/8, 1/8, 2/8, 4/8]))
    observed = curve.filter(pl.col('method') == 'observed').row(0, named=True)
    assert observed['sample_coverage'] == pytest.approx(summary['coverage'])
    assert observed['qD'] == 4 and observed['qD_lo'] <= 4 <= observed['qD_hi']
    assert curve['coverage_lo'].min() >= 0 and curve['coverage_hi'].max() <= 1
    assert curve.equals(abundance_coverage([1, 1, 2, 4], nboot=5, seed=7, threads=1)[1])
    zero, _ = abundance_coverage([1, 1, 3], nboot=5, seed=7, threads=1)
    assert zero['estimated_taxa'] == pytest.approx(3 + 4/5)
    single, _ = abundance_coverage([1], nboot=3, seed=7, threads=1)
    assert single['estimated_taxa'] == 1 and single['coverage_status'] == 'zero_doubleton_formula'
    for counts in ([], [0, 2], [1.5, 2], [True]):
        with pytest.raises(ValueError):
            abundance_coverage(counts, nboot=5, seed=7)
    with pytest.raises(ValueError, match='int32'):
        abundance_coverage([2**31], nboot=5, seed=7)


@pytest.mark.parametrize('geometry', ['levenshtein', 'sw'])
def test_graphs_batch_once_preserve_duplicate_occurrences_and_real_indels(geometry):
    pytest.importorskip('leidenalg')
    from vdjmatch.aggregate.reference_coverage import reference_graph, leiden_taxa
    records = pl.DataFrame({'cdr3': ['CASSLAAAF', 'CASSLAAAF', 'CASSLAAAAF', 'CAGGGGGGF'],
        'v': ['TRBV1'] * 4, 'j': ['TRBJ1-1'] * 4, 'group_id': [0] * 4})
    nodes, edges = reference_graph(records, geometry=geometry, radius=20,
        species='human', locus='TRB', threads=1)
    assert nodes.height == 3 and nodes['occurrences'].sum() == 4
    assert edges.height == 1
    membership = leiden_taxa(nodes, edges, resolution=1., seed=7)
    assert membership.group_by('community').agg(pl.col('occurrences').sum()).height == 2
    assert sorted(membership.group_by('community').agg(pl.col('occurrences').sum())['occurrences']) == [1, 3]
    assert membership.equals(leiden_taxa(nodes, edges, resolution=1., seed=7))
    with pytest.raises(ValueError, match='pair budget'):
        reference_graph(records, geometry=geometry, radius=20, species='human', locus='TRB', pair_budget=1)
    if geometry == 'levenshtein':
        with pytest.raises(ValueError, match='symmetric'):
            reference_graph(records, geometry=geometry, scope='1,0,1,1')


def test_full_sw_cdr_loop_distance_matches_independent_local_alignment():
    from vdjmatch.aggregate.reference_coverage import reference_graph
    from vdjmatch.match.geometry import load_v_loops
    from Bio.Align import PairwiseAligner, substitution_matrices
    records = pl.DataFrame({'cdr3': ['CASSLAAAF', 'CASSLAAAAF'],
        'v': ['TRBV1', 'TRBV19'], 'j': ['TRBJ1-1'] * 2, 'group_id': [0, 0]})
    aligner = PairwiseAligner(mode='local', substitution_matrix=substitution_matrices.load('BLOSUM62'),
        open_gap_score=-11, extend_gap_score=-1)
    model = load_v_loops('human')
    expected = 0
    for a, b in [(records['cdr3'][0], records['cdr3'][1]),
                 *[(model['TRBV1*01'][c].replace('.', ''), model['TRBV19*01'][c].replace('.', ''))
                   for c in ('cdr1', 'cdr2', 'cdr25')]]:
        expected += aligner.score(a, a) + aligner.score(b, b) - 2*aligner.score(a, b)
    nodes, edges = reference_graph(records, geometry='sw', radius=int(expected), species='human', locus='TRB')
    assert edges.height == 1 and edges['distance_ceiling'].item() == expected
    assert reference_graph(records, geometry='sw', radius=int(expected)-1, species='human', locus='TRB')[1].is_empty()


@pytest.mark.parametrize('geometry', ['levenshtein', 'sw'])
def test_reference_coverage_cli_uses_one_batch_for_real_and_control_graphs(tmp_path, monkeypatch, geometry):
    pytest.importorskip('leidenalg')
    import json
    import vdjmatch.evalue.mock_reference as mocks
    import vdjmatch.cluster as cluster
    from seqtree import gapblock
    from vdjmatch.cli.__main__ import main
    reference, control, prefix = (tmp_path / p for p in ('reference.tsv', 'control.tsv', 'coverage'))
    junctions = ['CASSLAAAF', 'CASSLAAAF', 'CASSLAAAAF', 'CAGGGGGGF']
    pl.DataFrame({'cdr3': junctions, 'v': ['TRBV1'] * 4, 'j': ['TRBJ1-1'] * 4,
        'species': ['HomoSapiens'] * 4, 'gene': ['TRB'] * 4, 'epitope': ['DEMO'] * 4}).write_csv(reference, separator='\t')
    pl.DataFrame({'junction_aa': sorted(set(junctions)), 'v_call': ['TRBV1'] * 3,
        'j_call': ['TRBJ1-1'] * 3, 'occurrences': [10] * 3}).write_csv(control, separator='\t')
    calls = []
    def pgen(ref, pool, **options):
        assert options['mismatches'] == 1
        calls.append('pgen')
        return pool.select('junction_aa').with_columns(pl.lit(.25).alias('pgen'))
    monkeypatch.setattr(mocks, 'compute_pgen', pgen)
    if geometry == 'levenshtein':
        native = cluster.overlap
        def batched(*args, **kwargs):
            calls.append('graph')
            return native(*args, **kwargs)
        monkeypatch.setattr(cluster, 'overlap', batched)
    else:
        from functools import wraps
        native = gapblock.grouped_count_batch
        @wraps(native)
        def batched(*args, **kwargs):
            calls.append('graph')
            return native(*args, **kwargs)
        monkeypatch.setattr(gapblock, 'grouped_count_batch', batched)
    args = ['reference-coverage', '--vdjdb', str(reference), '--control', str(control),
        '--locus', 'TRB', '--geometry', geometry, '--nboot', '3', '--mock-replicates', '2',
        '--output-prefix', str(prefix)]
    if geometry == 'sw':
        args += ['--sw-radius', '20']
    assert main(args) == 0
    assert calls == ['pgen', 'graph']
    summary = pl.read_csv(str(prefix)+'.coverage.tsv', separator='\t')
    assert summary.height == 6 and set(summary['population']) == {'reference', 'matched_control'}
    assert summary['observations'].to_list() == [4] * 6
    observed = summary.filter(pl.col('population') == 'reference')
    assert observed['observed_taxa'].to_list() == [3, 2]
    members = pl.read_csv(str(prefix)+'.communities.tsv', separator='\t')
    assert members.group_by('group_id').agg(pl.col('occurrences').sum())['occurrences'].to_list() == [4]*3
    manifest = json.loads((tmp_path/'coverage.manifest.json').read_text())
    assert manifest['search_batches'] == 1 and manifest['nboot'] == 3
    assert len(manifest['tables']) == 5 and manifest['control']['replicates'] == 2


@pytest.mark.parametrize('geometry', ['levenshtein', 'both'])
def test_combined_diagnostics_loads_control_and_pgen_once(tmp_path, monkeypatch, geometry):
    pytest.importorskip('leidenalg')
    import json
    import vdjmatch.evalue.mock_reference as mocks
    from vdjmatch.cli.__main__ import main
    reference, control, prefix = (tmp_path / p for p in ('ref.tsv', 'control.tsv', 'out'))
    seqs = ['CASSLAAAF', 'CASSLAAAAF', 'CAGGGGGGF']
    pl.DataFrame({'cdr3': seqs, 'v': ['TRBV1']*3, 'j': ['TRBJ1-1']*3,
        'species': ['HomoSapiens']*3, 'gene': ['TRB']*3, 'epitope': ['DEMO']*3}).write_csv(reference, separator='\t')
    pl.DataFrame({'junction_aa': seqs, 'v_call': ['TRBV1']*3, 'j_call': ['TRBJ1-1']*3,
        'occurrences': [10]*3}).write_csv(control, separator='\t')
    calls = []
    def pgen(ref, pool, **options):
        assert options['mismatches'] == 1
        calls.append('pgen')
        return pool.select('junction_aa').with_columns(pl.lit(.25).alias('pgen'))
    monkeypatch.setattr(mocks, 'compute_pgen', pgen)
    prepare = mocks._prepare_mock_control
    def prepare_once(*args, **kwargs):
        calls.append('prepare')
        return prepare(*args, **kwargs)
    monkeypatch.setattr(mocks, '_prepare_mock_control', prepare_once)
    args = ['reference-diagnostics', '--min-records', '1', '--vdjdb', str(reference), '--control', str(control),
        '--locus', 'TRB', '--geometry', geometry, '--scope', '2,1,1,2', '--mock-replicates', '2', '--nboot', '3',
        '--output-prefix', str(prefix)]
    if geometry == 'both':
        args += ['--sw-radius', '20']
    assert main(args) == 0
    assert calls == ['pgen', 'prepare']
    motifs = pl.read_csv(str(prefix)+'.motifs.tsv', separator='\t')
    assert set(motifs['motif_mode']) == {'exact3', 'wild4', 'imgt3', 'imgt_wild4'}
    manifest = json.loads((tmp_path/'out.levenshtein.manifest.json').read_text())
    assert manifest['shared_invocation_inputs'] is True
    timings = manifest['stage_seconds']
    assert set(timings) == {'graph_preparation', 'edge_sort_and_io', 'community_partition',
                            'rarefaction_and_export', 'other_table_exports', 'table_hashing'}
    assert timings['graph_preparation'] == manifest['graph_preparation_seconds']
    assert all(elapsed >= 0 for elapsed in timings.values())
    assert sum(timings.values()) <= manifest['seconds']


def test_sw_knee_keeps_raw_keys_and_imputes_missing_loop_templates(monkeypatch):
    from Bio.Align import PairwiseAligner, substitution_matrices
    from vdjmatch.aggregate.reference_coverage import sw_knee, reference_graph
    from vdjmatch.match import geometry
    records = pl.DataFrame({'cdr3': ['CASSLAAAF', 'CASSLAAAAF', 'CAGGGGGGF', 'CASSLAAAF', 'CASSLAAAF'],
        'v': ['TRBV1', 'TRBV1', 'TRBV1', 'TRBV1', 'TRBV1*99'],
        'j': ['TRBJ1-1']*5, 'group_id': [0, 0, 0, 1, 0]})
    captured = []
    def knee(values):
        captured.extend(sorted(values))
        return min(values)
    monkeypatch.setattr(geometry, 'kneedle_radius', knee)
    radius, curve = sw_knee(records, species='human', locus='TRB',
        cdr_loops=('cdr1', 'cdr2', 'cdr25'))
    aligner = PairwiseAligner(mode='local', substitution_matrix=substitution_matrices.load('BLOSUM62'),
        open_gap_score=-11, extend_gap_score=-1)
    seqs = records.filter(pl.col('group_id') == 0)['cdr3'].to_list()
    expected = sorted(min(aligner.score(a, a)+aligner.score(b, b)-2*aligner.score(a, b)
        for j, b in enumerate(seqs) if i != j) for i, a in enumerate(seqs))
    assert captured == expected and radius == min(expected)
    assert curve['nearest_distance'].null_count() == 1  # singleton pMHC only
    nodes, edges = reference_graph(records, geometry='sw', radius=radius, species='human', locus='TRB')
    missing = nodes.filter(~pl.col('geometry_available'))
    assert missing.is_empty()
    assert nodes.filter(pl.col('v_geometry_imputed'))['v'].to_list() == ['TRBV1*99']
    assert nodes['occurrences'].sum() == records.height
    assert not edges.filter(pl.col('a').is_in(missing['node'].implode()) | pl.col('b').is_in(missing['node'].implode())).height


def test_edit_search_deduplicates_geometry_only_and_bounds_actual_edges(monkeypatch):
    import vdjmatch.cluster as cluster
    from vdjmatch.aggregate.reference_coverage import reference_graph
    records = pl.DataFrame({'cdr3': ['CASSLAAAF', 'CASSLAAAF', 'CASSLAAAAF']*4,
        'v': ['TRBV1']*12, 'j': ['TRBJ1-1', 'TRBJ1-2', 'TRBJ1-1']*4,
        'group_id': np.repeat(np.arange(4), 3)})
    native = cluster.overlap
    calls = []
    def batched(seqs, **kwargs):
        calls.append(seqs)
        return native(seqs, **kwargs)
    monkeypatch.setattr(cluster, 'overlap', batched)
    nodes, edges = reference_graph(records, geometry='levenshtein', pair_budget=1)
    assert calls == [['CASSLAAAAF', 'CASSLAAAF']]
    assert nodes.height == 12 and edges.height == 12
    groups = nodes.select(pl.col('node').cast(pl.Int64).alias('a'), 'group_id')
    assert edges.join(groups, on='a').group_by('group_id').len()['len'].to_list() == [3]*4


def test_combined_invalid_graph_fails_before_loading_raw_inputs(tmp_path, capsys):
    from vdjmatch.cli.__main__ import main
    with pytest.raises(SystemExit, match='2'):
        main(['reference-diagnostics', '--vdjdb', str(tmp_path/'missing'), '--control', str(tmp_path/'missing-control'),
            '--locus', 'TRB', '--output-prefix', str(tmp_path/'out')])
    assert '--sw-radius or --sw-radius-knee' in capsys.readouterr().err


def test_native_bootstrap_coverage_matches_owning_python_curve():
    from vdjtools.stats import bootstrap_abundances, sample_coverage
    from vdjmatch.aggregate.reference_coverage import abundance_coverage
    for counts in ([1, 1, 2, 4], [1]*15000):
        _, curve = abundance_coverage(counts, nboot=5, seed=7, threads=2)
        depths = curve['m'].to_list()
        expected = np.asarray([sample_coverage(draw, m=depths)['sample_coverage'].to_numpy()
            for draw in bootstrap_abundances(counts, nboot=5, seed=7)])
        np.testing.assert_allclose(curve['coverage_lo'], np.quantile(expected, .025, axis=0), rtol=0, atol=1e-9)
        np.testing.assert_allclose(curve['coverage_hi'], np.quantile(expected, .975, axis=0), rtol=0, atol=1e-9)
    # A large occurrence total with one taxon is compressed, not a RAM estimate failure.
    summary, curve = abundance_coverage([10_000_000], nboot=5, seed=7)
    assert summary['observations'] == 10_000_000 and summary['observed_taxa'] == 1
    np.testing.assert_array_equal(curve['coverage_lo'], np.ones(curve.height))
    np.testing.assert_array_equal(curve['coverage_hi'], np.ones(curve.height))
    with pytest.raises(ValueError, match='int32 range'):
        abundance_coverage([2**31], nboot=5, seed=7)


def test_combined_uses_persisted_control_reductions_without_rebuilding(tmp_path, monkeypatch):
    from vdjmatch.cli.__main__ import main
    import vdjmatch.evalue.mock_reference as mocks
    from vdjmatch.io import control as control_reader
    seqs=['CASSLAAAF','CASSLAAAAF','CAGGGGGGF']
    reference,control,prefix,loaded=(tmp_path/p for p in ('ref.tsv','control.tsv','fresh','loaded'))
    pl.DataFrame({'cdr3':seqs,'v':['TRBV1']*3,'j':['TRBJ1-1']*3,
        'species':['HomoSapiens']*3,'gene':['TRB']*3,'epitope':['DEMO']*3}).write_csv(reference,separator='\t')
    pl.DataFrame({'junction_aa':seqs,'v_call':['TRBV1']*3,'j_call':['TRBJ1-1']*3,
        'occurrences':[10]*3}).write_csv(control,separator='\t')
    monkeypatch.setattr(mocks,'compute_pgen',lambda ref,pool,**kwargs:
        pool.select('junction_aa').with_columns(pl.lit(.25).alias('pgen')))
    args=['reference-diagnostics','--min-records','1','--vdjdb',str(reference),'--control',str(control),
        '--locus','TRB','--geometry','levenshtein','--mock-replicates','2','--nboot','3']
    assert main(args+['--output-prefix',str(prefix)])==0
    model=tmp_path/'control-model'
    assert main(['prepare-control','--control',str(control),'--species','human','--locus','TRB',
        '--output-dir',str(model)])==0
    monkeypatch.setattr(control_reader,'_raw_control',lambda *_:(_ for _ in ()).throw(AssertionError('raw control rebuilt')))
    assert main(args+['--control-model',str(model),'--output-prefix',str(loaded)])==0
    for suffix in ('.motifs.tsv','.genes.tsv','.information.tsv','.structures.tsv',
                   '.levenshtein.coverage.tsv','.levenshtein.communities.tsv'):
        a=pl.read_csv(str(prefix)+suffix,separator='\t',infer_schema_length=None)
        b=pl.read_csv(str(loaded)+suffix,separator='\t',infer_schema_length=None)
        assert a.equals(b),suffix

@pytest.mark.parametrize('geometry', ['levenshtein', 'sw'])
def test_graph_edge_sink_matches_retained_edges(geometry):
    from vdjmatch.aggregate.reference_coverage import reference_graph, leiden_taxa
    records = pl.DataFrame({'cdr3': ['CASSLAAAF', 'CASSLAAAAF', 'CASSLAAAF', 'CASSLAAAAF'],
        'v': ['TRBV1'] * 4, 'j': ['TRBJ1-1'] * 4, 'group_id': [0, 0, 1, 1]})
    options = dict(geometry=geometry, radius=20, species='human', locus='TRB')
    nodes, expected = reference_graph(records, **options)
    chunks = []
    streamed_nodes, empty = reference_graph(records, **options, edge_sink=chunks.append)
    actual = pl.concat(chunks).drop('group_id').sort('a', 'b')
    assert streamed_nodes.equals(nodes) and empty.is_empty()
    assert actual.equals(expected)
    assert leiden_taxa(nodes, actual, seed=7).equals(leiden_taxa(nodes, expected, seed=7))


def test_sw_hit_remap_crosses_native_chunks_and_preserves_group_memberships():
    from vdjmatch.aggregate.reference_coverage import reference_graph
    from itertools import islice, product
    words = [''.join(x) for x in islice(product('AGST', repeat=3), 30)]
    records = pl.DataFrame([dict(group_id=group, cdr3='CA'+word+'QF', v=v, j='TRBJ1')
        for group in range(8) for word in words for v in ('TRBV1', 'TRBV2')])
    records = pl.concat([records, records.head(4)])
    for threads in (1, 3):
        parts = []
        nodes, empty = reference_graph(records, geometry='sw', radius=0, cdr_loops=(),
            threads=threads, pair_budget=1_000_000, edge_sink=parts.append)
        assert empty.is_empty() and int(nodes['occurrences'].sum()) == records.height
        expected = nodes.select('group_id', 'cdr3', pl.col('node').alias('a')).join(
            nodes.select('group_id', 'cdr3', pl.col('node').alias('b')),
            on=['group_id', 'cdr3']).filter(pl.col('a') < pl.col('b')).select(
                pl.col('a', 'b').cast(pl.Int64), pl.lit(0, dtype=pl.Int64).alias('distance_ceiling')).sort('a', 'b')
        actual = pl.concat(parts).drop('group_id').sort('a', 'b')
        assert actual.equals(expected) and actual.height == 240
