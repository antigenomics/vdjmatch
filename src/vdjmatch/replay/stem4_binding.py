"""Source identity and calibration binding for retained stem4 producers."""

from pathlib import Path


PAIRED_STATISTIC='maximum of final selected linked, alpha and beta kernel scores'


def paired_call_event():
    """The declared any-axis event; no combined label or evidence ranking."""
    return dict(score_column='kernel_any_axis_score',statistic=PAIRED_STATISTIC,
        axes=['linked','alpha','beta'],selection='each axis: max restriction then max peptide; ties retained',
        linked='alpha+beta distance to genuine linked references',
        marginals='full compatible TRA/TRB references including unlinked observations',
        exact_policy='hit filtering only: linked both full junctions; marginals own full junction across V/J; fixed model populations retained')


def paired_pipeline_sources():
    """Pin both shipped paired producers and their shared event/binding definition."""
    import hashlib
    from importlib.resources import files
    package = files('vdjmatch')
    sources = {name: package / 'cli' / (name + '.py') for name in ('reference_calls', 'neighbours')}
    sources.update(calibration=package / 'replay' / 'stem4_binding.py',
                   paired_input=package / 'runner' / 'paired_input.py')
    return {name: hashlib.sha256(path.read_bytes()).hexdigest() for name, path in sources.items()}


def _bound_score_columns(binding):
    return ('score','kernel_any_axis_score') if binding['context'][1]=='paired' else ('score','kernel_score')

def pipeline_binding(manifest):
    """Canonical kernel and selected-event identity from either shipped producer.

    This is a provenance check, not calibration. A single-population cohort
    manifest can wrap its core producer; mixed populations require their
    own declared selection and null contract.
    """
    import hashlib
    import json
    from importlib.resources import files
    from ..match.geometry import load_v_loops

    try:
        if 'core_manifests' in manifest:
            if len(manifest['core_manifests']) != 1:
                raise ValueError('binding requires one single-chain population')
            manifest = manifest['core_manifests'][0]
        reference = manifest['reference']['input_sha256']
        policy = manifest['reference_population']
        if policy not in ('all-valid', 'curated-benchmark'):
            raise ValueError('binding requires a known reference population')
        if 'geometry' in manifest:
            options = manifest['options']
            if options['scorer'] != 'stem4':
                raise ValueError('binding requires final kernel scoring')
            if (manifest['selection'] != 'maximum restriction per peptide, then maximum peptide; exact score ties remain ambiguous'
                    or manifest['calibration_statistic'] != (PAIRED_STATISTIC if options['locus']=='paired' else 'final selected kernel_score; no component P/E transfer')):
                raise ValueError('binding selection/statistic is unsupported')
            geometry = {k:v for k,v in manifest['geometry'].items() if k != 'threads'}
            sources = {k:manifest['source_sha256'][k] for k in ('kernel','geometry','seqtree_native','seqtree_python')}
        else:
            options = manifest['parameters']
            if (not options['all_targets'] or options['background'] != 'vdjdb-other'
                    or options['neighbour_weighting'] != 'kernel'
                    or any(options.get(k) for k in ('epitope','mhc_a','mhc_b','targets_from_sample',
                        'withhold_epitope','reference_radius','nearest_rank','conditional_j','epitope_rules','chemistry'))):
                raise ValueError('binding requires the complete supported all-label kernel selection')
            g, kernel = manifest['distance_scale'], manifest['kernel']
            if kernel['score_column'] != 'kernel_score' or manifest['junction_end_trim']['n_terminal'] != 3:
                raise ValueError('binding statistic/trim is unsupported')
            geometry = dict(species={'HomoSapiens':'human','MusMusculus':'mouse'}[options['species']],
                matrix=g['matrix'], ctrim=manifest['junction_end_trim']['c_terminal'], v_loop_weight=g['v_loop_weight'],
                alphabet=g['alphabet'], stem_depth=g['stem_depth'], stem_weight=g['stem_weight'],
                exclude_exact=options['exclude_exact'], radius=g['radius'], kernel_scale=kernel['kernel_scale'],
                cutoffs=kernel['cutoffs'], cross_v=kernel['cross_v'], floor=.01, scorer=kernel['scorer'],
                matrix_scale=g['matrix_unit'], v_regions=g['v_regions'], position_weighting=options['position_weighting'])
            sources = {name:manifest['software'][key] for name,key in (
                ('kernel','kernel_source_sha256'), ('geometry','scorer_source_sha256'),
                ('seqtree_native','seqtree_native_sha256'), ('seqtree_python','seqtree_python_source_sha256'))}
        species, locus = options['species'], options['locus']
        organism = {'HomoSapiens':'human','MusMusculus':'mouse'}[species]
        if locus not in ('TRA','TRB','paired') or geometry['species'] != organism or not isinstance(geometry['exclude_exact'], bool):
            raise ValueError('binding requires one receptor population, species and exact policy')
        required_geometry = {'species','matrix','ctrim','v_loop_weight','alphabet','stem_depth','stem_weight',
            'exclude_exact','radius','kernel_scale','cutoffs','cross_v','floor','scorer','matrix_scale','v_regions','position_weighting'}
        if set(geometry) != required_geometry:
            raise ValueError('binding geometry is incomplete or unsupported')
        model_file = Path(str(files('vdjmatch.resources')/'vloops'/f'{organism}_v_loops.tsv'))
        file_hash = hashlib.sha256(model_file.read_bytes()).hexdigest()
        semantic_hash = hashlib.sha256(json.dumps(load_v_loops(organism), sort_keys=True, default=str).encode()).hexdigest()
        if (manifest['model_sha256'] != semantic_hash if 'geometry' in manifest
                else manifest['v_loop_model']['sha256'] != file_hash):
            raise ValueError('binding model differs from installed germline model')
        hashes = [reference, *sources.values()]
        if any(not isinstance(x,str) or len(x)!=64 or any(c not in '0123456789abcdef' for c in x) for x in hashes):
            raise ValueError('binding requires complete SHA-256 identities')
        if locus=='paired':
            if manifest.get('paired_call_event')!=paired_call_event():
                raise ValueError('binding requires the declared paired any-axis event')
            if manifest.get('paired_source_sha256')!=paired_pipeline_sources():
                raise ValueError('paired producer sources differ from installed sources')
            sources=dict(sources,**{'paired_'+k:v for k,v in manifest['paired_source_sha256'].items()})
        return dict(context=[species,locus], reference_population=policy, reference_sha256=reference,
            geometry=geometry, sources=sources, model_file_sha256=file_hash, model_semantic_sha256=semantic_hash,
            statistic=PAIRED_STATISTIC if locus=='paired' else 'final selected kernel_score',
            selection='independent linked/alpha/beta selections; maximum scalar only' if locus=='paired' else 'max restriction then max peptide; ties retained',
            exact_policy=(('hit filtering only: linked both full junctions; marginals own full junction across V/J; fixed model populations retained; no ordinary exact-retained transfer' if locus=='paired' else 'full-junction hit filtering across V/J; fixed model populations retained; no ordinary exact-retained transfer') if geometry['exclude_exact']
                          else 'exact evidence retained across all labels; ordinary annotation'))
    except (KeyError, TypeError, AttributeError) as exc:
        raise ValueError('binding manifest is missing required producer identities') from exc
