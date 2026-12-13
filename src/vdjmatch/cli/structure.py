"""Reference-only graph, junction-length and V/J-usage composition."""
from pathlib import Path


from . import cpu_budget

from ..reference import VDJDB_SPECIES

def reference_groups(raw, a):
    """Fixed full-pMHC groups or declared compatible unions shared by diagnostics."""
    import polars as pl
    from ..aggregate.candidates import PMHC
    if a.targets_from_sample:
        from ..io.airr import read_table
        from ..aggregate.assayed_targets import assayed_targets
        targets = read_table(a.targets_from_sample)
        if a.epitope:
            targets = targets.filter(pl.col('epitope').is_in(a.epitope))
        if 'query_id' not in targets.columns:
            targets = targets.with_row_index('query_id')
        return [(task, selected) for task, _, selected in
            assayed_targets(targets.select('query_id'), targets, raw, a.species)]
    return [(dict(zip(PMHC, key)), part) for key, part in raw.group_by(PMHC, maintain_order=True)]


def register(subparsers, name='reference-structure'):
    p = subparsers.add_parser(name, help=__doc__)
    p.add_argument('--vdjdb', required=True)
    p.add_argument('--species', default='HomoSapiens')
    p.add_argument('--locus', choices=['TRA','TRB'], required=True)
    p.add_argument('--epitope', action='append')
    p.add_argument('--targets-from-sample', help='compatible pMHC unions declared in an AIRR table')
    p.add_argument('--reference-population', choices=['curated-benchmark','all-valid'], default='curated-benchmark')
    p.add_argument('--control', help='raw rearrangement control for descriptive V/J event-frequency ratios')
    p.add_argument('--control-model', help='prepared immutable control directory from prepare-control')
    p.add_argument('--publicity', action='store_true', help='one batched Hamming<=1 control search for record publicity; requires --control')
    p.add_argument('--neighbor-draws', type=int, default=0,
                   help='uniform same-N clonotype draws from VDJdb and optional control; zero disables')
    p.add_argument('--motif-mode', choices=['exact3', 'imgt3', 'wild4', 'imgt_wild4', 'full20', 'all'],
                   default='imgt_wild4', help='control-relative motif projection (default: imgt_wild4)')
    p.add_argument('--epitope-idf', action='store_true', help='add eligible-epitope document IDF separately from control rarity; requires --control')
    p.add_argument('--mock-replicates', type=int, default=0,
                   help='Pgen-matched control TF-IDF envelopes; zero disables, otherwise at least two')
    p.add_argument('--pgen-features', help='validated PREFIX.features.parquet Hamming-1 bank for control matching')
    p.add_argument('--seed', type=int, default=0)
    p.add_argument('--threads', type=cpu_budget, default="0")
    p.add_argument('--output-prefix', required=True)
    from .epitope import add_options
    add_options(p, default=name == 'reference-diagnostics')
    p.set_defaults(func=main)
    return p


def main(a, *, return_inputs=False):
    import json
    import time
    import numpy as np
    import polars as pl
    from importlib.metadata import version
    from ..provenance import seqtree_native
    native_core = seqtree_native()
    from .. import db
    from ..aggregate.candidates import PMHC
    from ..aggregate.motif_information import motif_population, motif_selection_information
    from ..aggregate.germline_information import germline_projection_map, iter_germline_information
    from ..aggregate.length_profile import length_histogram, length_control, length_summary
    from ..aggregate.graph_acquisition import graph_acquisition, degree_diversity, clonotype_graph_degrees
    from ..aggregate.structure import composition, graph_profiles, reference_gene_usage, control_gene_usage, compare_gene_usage, gene_selection_information, _gene_expression
    from ..cluster import overlap
    from ..db.cache import sha256
    from ..evalue.control import _organism
    from ..match.geometry import load_v_loops, impute_reference_v_alleles
    from ..match.motifs import masked_motif_presence_counts
    from ..evalue.epitope_rules import _tokens
    from ..runner.annotation import _validate_output_paths

    start = time.monotonic()
    stages, previous = {}, start
    def mark(label):
        nonlocal previous
        now = time.monotonic()
        stages[label], previous = now-previous, now
        print(f'reference-structure {label}: {stages[label]:.3f}s', flush=True)
    if a.threads < 1:
        raise ValueError('positive threads required')
    if getattr(a, 'neighbor_draws', 0) < 0:
        raise ValueError('neighbor-draws must be nonnegative')
    if getattr(a, 'control_model', None) and not a.control:
        raise ValueError('--control-model requires its original --control input for validation')
    if getattr(a, 'publicity', False) and not a.control:
        raise ValueError('--publicity requires --control')
    if getattr(a, 'epitope_idf', False) and not a.control:
        raise ValueError('--epitope-idf requires --control')
    if a.motif_mode != 'imgt_wild4' and not a.control:
        raise ValueError('--motif-mode requires --control')
    if a.mock_replicates < 0 or a.mock_replicates == 1 or a.seed < 0:
        raise ValueError('mock-replicates must be zero or at least two; seed must be nonnegative')
    if a.mock_replicates and not a.control:
        raise ValueError('--mock-replicates requires --control')
    if a.pgen_features and (not a.mock_replicates or not a.control):
        raise ValueError('--pgen-features requires --control and --mock-replicates>=2')
    protected = [a.vdjdb]+([a.targets_from_sample] if a.targets_from_sample else [])+([a.control] if a.control else [])
    if a.pgen_features:
        protected += [a.pgen_features, a.pgen_features.removesuffix('.features.parquet')+'.manifest.json']
    prefix = _validate_output_paths(a.output_prefix, protected)
    organism = _organism(a.species)
    species = VDJDB_SPECIES[organism]
    events = None
    control_usage, control_info, control_motifs = None, None, None
    spectratype_control, spectratype_control_counts = None, None
    spectratype_rows, spectratype_bins = [], []
    motif_path, motif_rows, motif_written = None, 0, False
    if a.control:
        from ..io.control import _raw_control
        from ..evalue.mock_reference import control_events
        modes = (['exact3', 'wild4', 'imgt3', 'imgt_wild4'] if a.motif_mode == 'all' else
            ['exact3', 'wild4'] if a.motif_mode == 'full20' else [a.motif_mode])
        if getattr(a, 'control_model', None):
            from .control_model import load_control_model
            events, control_usage, control_motifs, control_info = load_control_model(
                a.control_model, a.control, species=organism, locus=a.locus, modes=modes)
            mark('control_model_loading')
        else:
            control_raw, control_info = _raw_control(a.control, retain_missing_genes=True)
            events = control_events(control_raw, species=organism, locus=a.locus)
            control_usage = control_gene_usage(events, locus=a.locus)
            mark('raw_control')
            control_motifs = {}
            for mode in modes:
                control_motifs[mode] = motif_population(events.rename({'junction_aa': 'cdr3'}), locus=a.locus, mode=mode)
                mark('control_motifs_'+mode)
            del control_raw
        prefix.parent.mkdir(parents=True, exist_ok=True)
        motif_path = Path(str(prefix)+'.motifs.tsv')
        control_info.update(path=str(Path(a.control).resolve()), sha256=sha256(Path(a.control)),
            event_keys=events.height, total_events=int(events['event_weight'].sum()))
        control_lengths, spectratype_control_counts = length_histogram(
            events, locus=a.locus, sequence_column='junction_aa')
        spectratype_control = length_control(control_lengths)
        spectratype_bins.append(control_lengths.with_columns(pl.lit(species).alias('species'),
            pl.lit(a.locus).alias('locus'), pl.lit('control').alias('population')))
        mark('control_spectratype')
        if not getattr(a, 'control_model', None):
            control_info.update(reader_sha256=sha256(Path(_raw_control.__code__.co_filename)),
                event_normalizer_sha256=sha256(Path(control_events.__code__.co_filename)))
    from .epitope import load_reference
    raw, epitope_info = load_reference(a, species)
    if a.reference_population == 'all-valid':
        raw = raw.with_columns(pl.col('cdr3').str.contains(r'^[ACDEFGHIKLMNPQRSTVWY]+$').fill_null(False).alias('reference_valid'))
    epitope_documents = {}
    if getattr(a, 'epitope_idf', False):
        from ..aggregate.motif_discrimination import epitope_motif_documents
        document_rows = db.load(a.vdjdb, species=species, gene=a.locus)
        valid = pl.col('cdr3').str.contains(r'^[ACDEFGHIKLMNPQRSTVWY]+$').fill_null(False)
        if a.reference_population == 'curated-benchmark':
            valid &= pl.col('reference_valid').fill_null(False)
        document_rows = document_rows.filter(valid)
        for mode in modes:
            epitope_documents[mode] = epitope_motif_documents(document_rows, locus=a.locus,
                mode=mode, min_records=a.min_records)
        del document_rows
        mark('epitope_motif_documents')
    model = load_v_loops(organism)
    alleles, imputed = impute_reference_v_alleles(raw['v'], model, locus=a.locus, junctions=raw['cdr3'], species=organism)
    raw = raw.with_columns(alleles.alias('_allele'), imputed)
    available = pl.col('reference_valid') & pl.col('_allele').is_not_null() & (pl.col('cdr3').str.len_chars() >= 8)
    groups = reference_groups(raw, a)
    # One batched native search for the whole reference population, then subset its
    # edges by declared target membership; no per-epitope native search loop.
    mixture_available = pl.col('reference_valid') & pl.col('cdr3').str.contains(r'^[ACDEFGHIKLMNPQRSTVWY]+$').fill_null(False)
    pgen, prepared_control, feature_identity = None, None, None
    if a.mock_replicates:
        from ..reference import pgen_model_identity
        from ..evalue.mock_reference import compute_pgen, _prepare_mock_control, load_pgen_features, PGEN_BINNING
        reference = raw.filter(mixture_available).rename({'cdr3': 'junction_aa'})
        if a.pgen_features:
            pgen, feature_identity = load_pgen_features(a.pgen_features, reference, events,
                species=organism, locus=a.locus)
        else:
            pgen = compute_pgen(reference, events, species=organism, locus=a.locus, threads=a.threads, mismatches=1)
        prepared_control = _prepare_mock_control(reference, events,
            pgen=pgen, species=organism, locus=a.locus, threads=a.threads)
    mark('reference_and_pgen')
    selected_nodes = [source.filter(mixture_available).select('cdr3') for _,source in groups]
    nodes = (pl.concat(selected_nodes).unique(maintain_order=True) if selected_nodes else raw.head(0).select('cdr3')).with_row_index('_node')
    publicity = None
    if getattr(a, 'publicity', False):
        from ..aggregate.publicity import junction_publicity
        publicity = junction_publicity(nodes['cdr3'], events['junction_aa'], threads=a.threads)
        mark('control_publicity')
    pairs = overlap(nodes['cdr3'].to_list(),scope='1,0,0,1',threads=a.threads) if nodes.height else None
    edges = pairs.filter(pl.col('a_idx')<pl.col('b_idx')).select('a_idx','b_idx') if pairs is not None else None
    memberships = []
    for group_id, (_, source) in enumerate(groups):
        memberships.append(source.filter(available).select('cdr3').unique(maintain_order=True)
            .with_row_index('_local').join(nodes,on='cdr3',validate='1:1')
            .sort('_local')
            .with_columns(pl.lit(group_id).alias('_group')))
    membership = pl.concat(memberships) if memberships else None
    grouped_edges = {}
    if membership is not None and edges is not None and edges.height:
        left = membership.select(pl.col('_node').cast(pl.Int64).alias('a_idx'),'_group',pl.col('_local').alias('a'))
        right = membership.select(pl.col('_node').cast(pl.Int64).alias('b_idx'),'_group',pl.col('_local').alias('b'))
        local = edges.join(left,on='a_idx',how='inner',validate='m:m').join(
            right,on=['b_idx','_group'],how='inner',validate='m:1')
        grouped_edges = {key[0]: frame.select('a','b') for key, frame in local.group_by('_group')}
    from ..aggregate.reference_combination import graph_mixture_weights
    mixture_parts = [source.filter(mixture_available).select('cdr3', 'v').with_columns(
        pl.lit(i, dtype=pl.UInt32).alias('group_id')) for i, (_, source) in enumerate(groups)]
    mixture_records = pl.concat(mixture_parts) if mixture_parts else None
    if mixture_records is not None and mixture_records.height:
        edge_names = edges.join(nodes.select(pl.col('_node').cast(pl.Int64).alias('a_idx'),
            pl.col('cdr3').alias('cdr3_a')), on='a_idx').join(nodes.select(
                pl.col('_node').cast(pl.Int64).alias('b_idx'), pl.col('cdr3').alias('cdr3_b')), on='b_idx').select('cdr3_a', 'cdr3_b')
        mixture_full, _ = graph_mixture_weights(mixture_records, threads=a.threads, hamming_edges=edge_names, include_punctures=False)
    else:
        mixture_full = None
    # Degree distributions use every valid full junction, including those without
    # a resolved V model. Reuse the same native edges as the scoring mixture.
    degree_membership = pl.concat([
        source.select('cdr3').unique(maintain_order=True).with_row_index('_local')
        .join(nodes, on='cdr3', validate='1:1').with_columns(pl.lit(i).alias('_group'))
        for i, source in enumerate(selected_nodes)]) if selected_nodes else None
    degree_edges = {}
    if degree_membership is not None and edges is not None and edges.height:
        left = degree_membership.select(pl.col('_node').cast(pl.Int64).alias('a_idx'),
            '_group', pl.col('_local').alias('a'))
        right = degree_membership.select(pl.col('_node').cast(pl.Int64).alias('b_idx'),
            '_group', pl.col('_local').alias('b'))
        joined = edges.join(left, on='a_idx', validate='m:m').join(
            right, on=['b_idx', '_group'], validate='m:1')
        degree_edges = {key[0]: part.select('a', 'b') for key, part in joined.group_by('_group')}
    degree_nodes = {key[0]: part.sort('_local') for key, part in
                    degree_membership.group_by('_group')} if degree_membership is not None else {}
    summaries, degree_rows, length_tables, gene_tables, acquisition_tables, clonotype_rows = [], [], [], [], [], []
    mark('reference_graphs')
    for group_id, (task, source) in enumerate(groups):
        retained = source.filter(available)
        junctions = memberships[group_id]
        local_edges = grouped_edges[group_id].iter_rows() if group_id in grouped_edges else []
        full, _ = graph_profiles(junctions.height,local_edges,include_punctures=False)
        v_full, _ = composition(retained,junctions,include_punctures=False)
        context = dict(_mixture_group=group_id,species=species,locus=a.locus,**task,source_observations=source.height,
                       unavailable_records=source.height-retained.height,
                       v_geometry_imputed_records=int(source['v_geometry_imputed'].sum()))
        gene_context = {k: v for k, v in context.items() if k != '_mixture_group'}
        if spectratype_control is not None:
            histogram, counts = length_histogram(source.filter(pl.col('reference_valid')), locus=a.locus)
            # Preserve the complete selected-source denominator alongside valid-key counts.
            counts.update(source_rows=source.height, dropped_rows=source.height-counts['selected_rows'])
            spectratype_rows.append(gene_context | length_summary(histogram, spectratype_control) |
                {'reference_'+key: value for key, value in counts.items()})
            spectratype_bins.append(histogram.with_columns(pl.lit('reference').alias('population'),
                *[pl.lit(value).alias(key) for key, value in gene_context.items()]))
        gene_tables.append(reference_gene_usage(source.filter(mixture_available), locus=a.locus).with_columns(
            *[pl.lit(value).alias(key) for key, value in gene_context.items()]))
        for mode, control_motif in (control_motifs or {}).items():
            motifs = motif_selection_information(source.filter(mixture_available), control_motif, locus=a.locus, mode=mode).with_columns(
                *[pl.lit(value).alias(key) for key, value in gene_context.items()])
            if epitope_documents:
                motifs = motifs.join(epitope_documents[mode],
                    on=['v_gene', 'junction_length', 'length_scope', 'motif'],
                    how='left', nulls_equal=True, validate='m:1', maintain_order='left').with_columns(
                        pl.col('idf').alias('control_idf'),
                        (pl.col('reference_fraction')*pl.col('epitope_idf')).alias('conditional_epitope_tfidf'),
                        pl.when(pl.col('control_keys') > 0).then(
                            (pl.col('control_keys')/pl.col('control_with_motif')).log(2)).alias('conditional_control_idf_bits'))
            if a.mock_replicates and source.filter(mixture_available).height:
                import hashlib
                from ..aggregate.motif_information import motif_bootstrap
                task_seed = int.from_bytes(hashlib.sha256(json.dumps(
                    [a.seed, species, a.locus, task], sort_keys=True).encode()).digest()[:8], 'little')
                motifs = motif_bootstrap(source.filter(mixture_available), events, control_motif,
                    motifs, pgen=pgen, locus=a.locus, species=organism,
                    replicates=a.mock_replicates, seed=task_seed, threads=a.threads,
                    prepared_control=prepared_control)
            elif a.mock_replicates:
                motifs = motifs.with_columns(pl.lit(a.mock_replicates).alias('control_replicates'),
                    *[pl.lit(None, dtype=pl.Float64).alias(c) for c in
                      ('control_tfidf_mean', 'control_tfidf_lo', 'control_tfidf_hi')])
            with motif_path.open('ab' if motif_written else 'wb') as stream:
                motifs.write_csv(stream, separator='\t', include_header=not motif_written)
            motif_written = True
            motif_rows += motifs.height
            del motifs
        n = selected_nodes[group_id].unique().height
        endpoints = degree_edges[group_id].to_numpy().ravel() if group_id in degree_edges else np.array([], dtype=np.int64)
        degrees = np.bincount(endpoints, minlength=n)
        values, counts = np.unique(degrees, return_counts=True)
        edge_count = len(endpoints) // 2
        assert int(degrees.sum()) == 2 * edge_count
        degree_context = {k: v for k, v in context.items() if k != '_mixture_group'}
        degree_context['modeled_unavailable_records'] = degree_context.pop('unavailable_records')
        degree_context['invalid_reference_records'] = source.height - source.filter(mixture_available).height
        degree_context.update(graph_population='all_valid_junctions', graph_scope='full_reference',
                              junctions=n, graph_edges=edge_count)
        degree_rows.extend(degree_context | dict(degree=int(d), inclusive_degree=int(d)+1, junction_count=int(c))
                           for d, c in zip(values, counts))
        if not n:
            degree_rows.append(degree_context | dict(degree=None, inclusive_degree=None, junction_count=0))
        clone_keys = source.filter(mixture_available).select('cdr3',
            _gene_expression(a.locus, 'V').alias('v_gene'), _gene_expression(a.locus, 'J').alias('j_gene')).unique()
        unresolved_clones = int((clone_keys['v_gene'].is_null() | clone_keys['j_gene'].is_null()).sum())
        multiplicities = clone_keys.group_by('cdr3').len()
        multiplicities = degree_nodes[group_id].sort('_local').select('cdr3').join(
            multiplicities, on='cdr3', validate='1:1', maintain_order='left')['len'].to_numpy().astype(np.int64) if n else np.array([], dtype=np.int64)
        clone_degrees = clonotype_graph_degrees(multiplicities, np.sort(endpoints.reshape(-1, 2), axis=1))
        clone_n, clone_edges = len(clone_degrees), int(clone_degrees.sum())//2
        clone_context = degree_context | dict(graph_population='all_valid_junction_Vgene_Jgene_clonotypes',
            clonotypes=clone_n, graph_edges=clone_edges, unresolved_gene_clonotypes=unresolved_clones)
        clone_values, clone_counts = np.unique(clone_degrees, return_counts=True)
        clonotype_rows.extend(clone_context | dict(degree=int(d), inclusive_degree=int(d)+1, clonotype_count=int(c))
            for d, c in zip(clone_values, clone_counts))
        if not clone_n:
            clonotype_rows.append(clone_context | dict(degree=None, inclusive_degree=None, clonotype_count=0))
        depths = np.unique(np.rint(np.geomspace(1, clone_n, min(clone_n, 25))).astype(np.int64)) if clone_n else np.array([], dtype=np.int64)
        acquisition = graph_acquisition(clone_degrees, depths)
        acquisition_tables.append(acquisition.rename({c: c.replace('junctions', 'clonotypes')
            for c in acquisition.columns if 'junctions' in c}).with_columns(
                *[pl.lit(value).alias(key) for key, value in clone_context.items()]))
        # Local node indices, not join order, align junction lengths with degrees.
        length_graph = degree_nodes[group_id].select(
            pl.col('cdr3').str.len_chars().alias('junction_length')).with_columns(
                pl.Series('degree', degrees)).group_by('junction_length').agg(
                    pl.len().alias('junctions'),
                    (pl.col('degree').sum() // 2).alias('graph_edges'),
                    (pl.col('degree') == 0).sum().alias('isolated_junctions'),
                    pl.col('degree').mean().alias('mean_degree'),
                    (pl.col('degree') == 0).mean().alias('isolated_fraction')) if n else None
        length_counts = source.filter(mixture_available).with_columns(
            pl.col('cdr3').str.len_chars().alias('junction_length'), available.alias('_modeled')
        ).group_by('junction_length').agg(pl.len().alias('valid_reference_records'),
                                        pl.col('_modeled').sum().alias('modeled_reference_records'))
        length_context = {k: v for k, v in degree_context.items() if k not in ('junctions', 'graph_edges')}
        if n:
            length_table = length_graph.join(length_counts, on='junction_length', validate='1:1')
        else:
            length_table = pl.DataFrame(dict(junction_length=[None], junctions=[0], graph_edges=[0],
                isolated_junctions=[0], mean_degree=[None], isolated_fraction=[None],
                valid_reference_records=[0], modeled_reference_records=[0]))
        length_tables.append(length_table.with_columns(
            *[pl.lit(value).alias(key) for key, value in length_context.items()]))
        degree_summary = dict(hamming_junctions=n, hamming_graph_edges=edge_count,
            hamming_mean_degree=float(degrees.mean()) if n else None,
            hamming_degree_variance=float(degrees.var()) if n else None,
            hamming_max_degree=int(degrees.max()) if n else None,
            hamming_isolated_fraction=float(np.count_nonzero(degrees == 0) / n) if n else None)
        degree_summary.update(degree_diversity(clone_degrees), degree_clonotypes=clone_n,
            degree_clonotype_edges=clone_edges, degree_unresolved_gene_clonotypes=unresolved_clones)
        degree_summary.update({f'hamming_{name}_degree': float(np.quantile(degrees, q)) if n else None
                               for name, q in [('q10', .1), ('median', .5), ('q90', .9)]})
        if publicity is not None:
            public_records = source.filter(mixture_available).select('cdr3').join(publicity, on='cdr3', validate='m:1')
            control_n = publicity['control_junctions'][0] if publicity.height else events['junction_aa'].n_unique()
            count = public_records.height
            hits = int((public_records['control_hamming1_junctions'] > 0).sum())
            matches = int(public_records['control_hamming1_junctions'].sum())
            degree_summary.update(publicity_valid_source_records=count,
                publicity_invalid_source_records=source.height-count,
                publicity_control_junctions=control_n, publicity_matched_source_records=hits,
                publicity_record_control_pairs=matches,
                publicity_record_fraction=hits/count if count else None,
                publicity_mean_control_fraction=matches/(count*control_n) if count else None)
        summaries.append(context | full | v_full | degree_summary | dict(structure_status='available' if full['junctions'] else 'empty_reference'))
        mark('target_'+str(group_id))
    prefix.parent.mkdir(parents=True,exist_ok=True)
    summary_path = Path(str(prefix)+'.structures.tsv')
    degree_path = Path(str(prefix)+'.degrees.tsv')
    clonotype_degree_path = Path(str(prefix)+'.clonotype-degrees.tsv')
    acquisition_path = Path(str(prefix)+'.graph-acquisition.tsv')
    length_path = Path(str(prefix)+'.lengths.tsv')
    gene_path = Path(str(prefix)+'.genes.tsv')
    if not summaries:
        raise ValueError('no declared reference targets')
    summary = pl.DataFrame(summaries, infer_schema_length=None).with_columns(pl.col('_mixture_group').cast(pl.UInt32))
    if mixture_full is not None:
        weights = {'original_weight', 'gapblock_weight', 'stem4_weight'}
        def names(frame):
            return frame.rename({c: '_mixture_group' if c == 'group_id' else
                c if c in weights else 'mixture_' + c for c in frame.columns})
        summary = summary.join(names(mixture_full), on='_mixture_group', how='left', validate='1:1', maintain_order='left')
    else:
        summary = summary.with_columns(*[pl.lit(None, dtype=pl.Float64).alias(c)
            for c in ('original_weight', 'gapblock_weight', 'stem4_weight')],
            pl.lit('empty_reference').alias('mixture_weight_status'))
    summary.drop('_mixture_group').write_csv(summary_path, separator='\t')
    pl.concat(acquisition_tables, how='diagonal_relaxed').write_csv(acquisition_path, separator='\t')
    pl.DataFrame(clonotype_rows, schema_overrides={'degree': pl.Int64, 'inclusive_degree': pl.Int64,
        'clonotype_count': pl.Int64}, infer_schema_length=None).write_csv(clonotype_degree_path, separator='\t')
    tables = [summary_path, degree_path, length_path, gene_path, acquisition_path, clonotype_degree_path]
    neighbor_info = None
    if getattr(a, 'neighbor_draws', 0):
        from ..aggregate.neighbor_background import uniform_neighbor_draws, compare_neighbor_draws, DRAW_SCHEMA
        background = db.load(a.vdjdb, species=species, gene=a.locus)
        valid = pl.col('cdr3').str.contains(r'^[ACDEFGHIKLMNPQRSTVWY]+$').fill_null(False)
        if a.reference_population == 'curated-benchmark':
            valid &= pl.col('reference_valid').fill_null(False)
        populations = [('vdjdb', background.filter(valid))]
        if a.control:
            populations.append(('control', events.rename({'junction_aa': 'cdr3'})))
        draws, comparisons, counts, batches = [], [], {}, 0
        for name, population in populations:
            clones = population.select('cdr3', _gene_expression(a.locus, 'V').alias('v_gene'),
                _gene_expression(a.locus, 'J').alias('j_gene')).unique().sort('cdr3', 'v_gene', 'j_gene', nulls_last=True)
            counts[name] = clones.height
            sizes = summary.filter(pl.col('degree_clonotypes').is_between(1, clones.height))['degree_clonotypes'].unique().to_list()
            draw = (uniform_neighbor_draws(clones['cdr3'], sizes, replicates=a.neighbor_draws,
                seed=a.seed, threads=a.threads) if sizes else pl.DataFrame(schema=DRAW_SCHEMA))
            batches += bool(sizes)
            comparisons.append(compare_neighbor_draws(summary, draw, population_clonotypes=clones.height)
                .with_columns(pl.lit(name).alias('background')))
            draws.append(draw.with_columns(pl.lit(name).alias('background')))
        for suffix, frame in [('neighbor-draws', pl.concat(draws)),
                ('neighbor-background', pl.concat(comparisons))]:
            path = Path(str(prefix)+'.'+suffix+'.tsv')
            frame.write_csv(path, separator='\t')
            tables.append(path)
        neighbor_info = dict(replicates=a.neighbor_draws, seed=a.seed, populations=counts,
            sampling='uniform distinct junction/V-gene/J-gene clonotypes without replacement; abundance ignored; shared nested prefixes across N',
            geometry='full-junction inclusive Hamming<=1, self excluded, exact links between distinct clonotypes retained',
            native_batches=batches,
            interpretation='observed density or connected fraction divided by its draw mean; no knee selection, Pgen matching or significance test',
            source_sha256=sha256(Path(uniform_neighbor_draws.__code__.co_filename)))
        mark('uniform_neighbor_backgrounds')
    if spectratype_control is not None:
        spectratype_path = Path(str(prefix)+'.spectratype.tsv')
        spectratype_lengths_path = Path(str(prefix)+'.spectratype-lengths.tsv')
        pl.DataFrame(spectratype_rows, infer_schema_length=None).write_csv(spectratype_path, separator='\t')
        pl.concat(spectratype_bins, how='diagonal_relaxed').write_csv(spectratype_lengths_path, separator='\t')
        tables.extend([spectratype_path, spectratype_lengths_path])
    gene_usage = pl.concat(gene_tables, how='vertical_relaxed')
    germline_info = None
    if control_usage is not None:
        gene_usage = compare_gene_usage(gene_usage, control_usage)
        gene_usage, information = gene_selection_information(gene_usage)
        information_path = Path(str(prefix)+'.information.tsv')
        information.write_csv(information_path, separator='\t')
        tables.append(information_path)
        control_path = Path(str(prefix)+'.control-genes.tsv')
        control_usage.with_columns(pl.lit(species).alias('species'), pl.lit(a.locus).alias('locus')).write_csv(
            control_path, separator='\t')
        tables.extend([control_path, motif_path])
        mapping = germline_projection_map(model, locus=a.locus)
        mapping_path = Path(str(prefix)+'.germline-map.tsv')
        factor_path = Path(str(prefix)+'.germline.tsv')
        information_path = Path(str(prefix)+'.germline-information.tsv')
        mapping.write_csv(mapping_path, separator='\t')
        factor_rows, information_rows = 0, 0
        for number, (factors, information) in enumerate(iter_germline_information(gene_usage, control_usage, mapping)):
            for path, frame in ((factor_path, factors), (information_path, information)):
                with path.open('ab' if number else 'wb') as stream:
                    frame.write_csv(stream, separator='\t', include_header=number == 0)
            factor_rows += factors.height
            information_rows += information.height
        tables.extend([mapping_path, factor_path, information_path])
        germline_info = dict(factor_rows=factor_rows, information_rows=information_rows,
            sampling_unit='original distinct full-junction/V-gene keys; no deduplication after residue projection',
            projections='one-based aligned cdr1/cdr2/cdr25 columns; full AA and 11 IMGT classes separately',
            allele_policy='all bundled alleles of a gene must agree per column; no default allele or inferred allele frequencies',
            missing_policy='missing gene/model/loop or allele-dependent column keeps all mass; missing consensus/length contributions use flagged neutral zero-bit imputation; residue lower-bound availability remains explicit',
            gap_policy='dot is aligned absence within a populated loop; an entirely empty loop template is unavailable',
            interpretation='consensus bits/KL describe gene-consensus categories; residue_bits_lower allows every compatible or unresolved control allele; correlated positions are not additive',
            reducer_sha256=sha256(Path(iter_germline_information.__code__.co_filename)))
    gene_usage.write_csv(gene_path, separator='\t')
    pl.DataFrame(degree_rows, schema_overrides={'degree': pl.Int64, 'junction_count': pl.Int64},
        infer_schema_length=None).write_csv(degree_path, separator='\t')
    pl.concat(length_tables, how='vertical_relaxed').sort('species', 'locus', *PMHC, 'junction_length').write_csv(
        length_path, separator='\t')
    from .epitope import write_tables
    tables.extend(write_tables(prefix, epitope_info))
    Path(str(prefix)+'.manifest.json').write_text(json.dumps(dict(reference=db.provenance(a.vdjdb),
        reference_population=a.reference_population, species=species,locus=a.locus,threads=a.threads,
        **epitope_info,
        epitope=a.epitope, targets_sha256=sha256(Path(a.targets_from_sample)) if a.targets_from_sample else None,
        software={name:version(name) for name in ('vdjmatch','seqtree','vdjtools','polars','numpy')},
        native_sha256=sha256(Path(native_core.__file__)),
        v_model_sha256=sha256(Path(load_v_loops.__code__.co_filename).parents[1]/'resources/vloops'/f'{organism}_v_loops.tsv'),
        loader_sha256=sha256(Path(db.load.__code__.co_filename)),
        search_source_sha256=sha256(Path(overlap.__code__.co_filename)),
        native_batches=1 if nodes.height else 0, searched_unique_junctions=nodes.height,
        uniform_neighbor_background=neighbor_info,
        global_hamming_edges=edges.height if edges is not None else 0, targets=len(summaries),
        mixture_weights='gap=1-sum_L p_L^2; stem4=sum_LV p_LV^2-sum_LVC p_LVC^2; original=remainder',
        mixture_population='all valid full AA junction/V-gene keys; unknown or ambiguous V is explicit category; source records counted separately',
        modeled_population='resolved or flagged fixed co-locus V-loop template and junction length >=8; original receptor keys retained',
        mixture_source_sha256=sha256(Path(graph_mixture_weights.__code__.co_filename)),
        graph_scope='full-junction Hamming<=1; no indels',
        graph_node_unit='unique full junction', v_usage_unit='unique full junction/resolved V allele keys; gene-level categories',
        degree_population='all valid full junctions, including unresolved V; fixed full reference',
        degree_quantiles='linear interpolation of the unique-junction degree distribution',
        clonotype_degree_population='distinct full-junction/V-gene/J-gene keys; unambiguous alleles pooled by shared gene parser; unresolved gene categories retained and counted; source fields unchanged',
        inclusive_degree='degree+1; self counted once; inclusive degree 1 is an orphan',
        graph_acquisition=dict(sampling='uniform distinct full-junction/V-gene/J-gene clonotype vertices without replacement; fixed observed Hamming<=1 induced graph; exact junction matches retain different V/J genes; unresolved categories retained',
            depths='up to 25 rounded geometric depths from 1 through N; no extrapolation',
            orphan_probability='choose(N-1-d,m-1)/choose(N-1,m-1); d excludes self',
            expected_edges='E*m*(m-1)/(N*(N-1)); E observed undirected edges',
            interpretation='observed graph acquisition only; not unseen-family coverage or taxon-abundance C-index',
            hill='uniform vertex p=1/N; binary self-inclusive Hamming similarity Z; ordinariness Zp=(degree+1)/N; graph_hill0=mean(1/Zp), graph_hill1=exp(-mean(log(Zp))), graph_hill2=1/mean(Zp); enrichment=N/Hill',
            degree_chao='existing vdjtools Chao1/sample_coverage with synthetic counts degree+1; degree_mass=sum(degree+1), singletons=orphans, doubletons=degree-one vertices; descriptive degree-mass proxy, not unseen-family coverage',
            source_sha256=sha256(Path(graph_acquisition.__code__.co_filename))),
        length_coverage='exact junction length; all valid reference records and unique junctions; modeled records counted separately; no cross-length Hamming edges',
        gene_usage='all valid reference rows; V/J alleles pooled; unresolved calls retained; full and exact-length strata; record and junction/gene-key denominators explicit',
        control=control_info,
        publicity=(dict(search='Hamming<=1 full junction; substitutions only; exact control matches retained',
            unit='valid reference source records; repeated records retain their weight; distinct control junctions',
            record_fraction='matched valid source records / all valid source records',
            mean_control_fraction='record-control matching pairs / (valid source records * distinct control junctions)',
            native_batches=1, source_sha256=sha256(Path(junction_publicity.__code__.co_filename)))
            if publicity is not None else None),
        spectratype=(dict(sampling_unit='distinct full-junction/V-gene/J-gene keys; V/J alleles pooled; source records and event multiplicities do not weight keys',
            missing_policy='unresolved V/J retained as explicit null key categories; invalid reference rows counted separately; unsupported lengths retained',
            cdf_max_distance='maximum absolute empirical CDF gap; KS effect only, no p-value',
            length_information='KL(reference||control) and equal-mixture Jensen-Shannon divergence in bits/key; no smoothing; unsupported control length gives infinite KL; descriptive, not a support test',
            wasserstein1='sum of absolute CDF gaps across integer lengths; amino-acid residues',
            shifts='reference minus control mean and ordinary sample median; amino-acid residues',
            central_interval='smallest control length with CDF>=0.025 and CDF>=0.975; both endpoints included',
            tails='keys strictly outside the inclusive control interval, divided by all selected keys',
            control_counts=spectratype_control_counts, control_cdf_builds=1,
            reducer_sha256=sha256(Path(length_summary.__code__.co_filename))) if spectratype_control is not None else None),
        gene_control_comparison=('reference record/key fractions divided by control event fractions; no smoothing; unresolved genes, absent control genes and absent control lengths explicit; descriptive composition only'
            if control_info is not None else None),
        motif_information=(dict(rows=motif_rows, mode=a.motif_mode,
            modes=modes,
            epitope_idf=(dict(documents='distinct epitopes with >=min_records valid source records in complete same-species/locus reference, independently of target filters',
                conditioning='V gene, pooled or exact length; one token-presence vote per epitope',
                formula='1+ln((epitope_documents+1)/(epitope_document_frequency+1))',
                tfidf='reference_fraction * epitope_idf; reference_fraction conditional on V/length',
                control='control_idf aliases original global control-junction idf; conditional_control_idf_bits=log2(control_keys/control_with_motif), infinity if absent',
                interpretation='epitope discrimination descriptor versus control rarity; neither proves germline origin',
                source_sha256=sha256(Path(epitope_motif_documents.__code__.co_filename)))
                if epitope_documents else None),
            k=None if a.motif_mode in {'all', 'full20'} else 4 if 'wild' in a.motif_mode else 3,
            masks=None if a.motif_mode in {'all', 'full20'} else [0,1,2,3] if 'wild' in a.motif_mode else [],
            alphabet=None if a.motif_mode == 'all' else '11 IMGT classes' if 'imgt' in a.motif_mode else '20 amino acids',
            views=[dict(mode=mode, k=4 if 'wild' in mode else 3,
                masks=[0,1,2,3] if 'wild' in mode else [],
                alphabet='11 IMGT classes' if 'imgt' in mode else '20 amino acids') for mode in modes], token_scope='full junction; once-per-key presence',
            sampling_unit='distinct full-junction/V-gene keys on both sides',
            scopes='within V, pooled lengths and exact length',
            statistic='presence log2 likelihood ratio and binary presence/absence KL; overlapping tokens are not independent',
            joint_projection='stratum_bits + presence_bits = joint_presence_bits; whole-population junction/V-gene totals; one token projection only',
            row_policy='reference-observed tokens only; no automatic scorer/threshold; missing control support stays unavailable',
            tfidf='TF=n/total_reference_keys; IDF=1+ln((total_control_keys+1)/(global_control_document_frequency+1)); documents=distinct junction/V-gene keys',
            control_resampling=(dict(replicates=a.mock_replicates, seed=a.seed, pgen_binning=PGEN_BINNING,
                law='existing uniform event-slot sampling without replacement within one-bit Pgen strata; source-record counts matched before key deduplication; no V/J/length matching',
                envelope='2.5/97.5 percentiles of matched control TF-IDF; absent mock features zero; fixed full-control IDF',
                seed_policy='SHA256(seed,species,locus,full-pMHC task), first 8 bytes little-endian',
                pgen_model=('validated durable Hamming-1 marginal junction Pgen' if feature_identity else
                    'bundled human OLGA or mouse ARDA; fresh native marginal junction Pgen'),
                pgen_features=feature_identity,
                pgen_model_identity=feature_identity['model'] if feature_identity else pgen_model_identity(organism, a.locus),
                pgen_source_sha256=sha256(Path(compute_pgen.__code__.co_filename))) if a.mock_replicates else None),
            reference_keys_without_fourmer=int(gene_usage.filter((pl.col("segment")=="V") &
                (pl.col("length_scope")=="exact_length") & (pl.col("junction_length")<4))["junction_gene_keys"].sum()),
            reducer_sha256=sha256(Path(motif_selection_information.__code__.co_filename)),
            counter_sha256=sha256(Path(masked_motif_presence_counts.__code__.co_filename)),
            tokenizer_sha256=sha256(Path(_tokens.__code__.co_filename))) if control_info is not None else None),
        selection_information=(dict(sampling_unit='distinct full-junction/segment-gene keys in both populations; V and J separate',
            units='log2 likelihood-ratio bits per junction/gene key',
            decomposition='I(length,gene)=I(length)+I(gene|length); marginal gene information also reported',
            missing_support='all original mass retained; incomplete expectations null; no smoothing or renormalization',
            reducer_sha256=sha256(Path(gene_selection_information.__code__.co_filename))) if control_info is not None else None),
        germline_information=germline_info,
        entropy_units='natural logarithms', length_units='amino-acid residues, conserved anchors included',
        exclusion='none: model composition and weights use the fixed full reference; benchmark exclusion applies only to hit lists',
        interpretation='reference-only morphology and fixed graph-mixture heuristic; no label fit, recognition probability or P/E-value',
        source_sha256=sha256(Path(__file__)), reducer_sha256=sha256(Path(graph_profiles.__code__.co_filename)),
        stage_seconds=stages, tables={str(p.name):sha256(p) for p in tables}, seconds=time.monotonic()-start),indent=2)+'\n')
    return dict(raw=raw, events=events, pgen=pgen, control_info=control_info,
        prepared_control=prepared_control, pgen_features=feature_identity, epitope_info=epitope_info) if return_inputs else 0
