"""Bind retained stem4/kernel score banks and calibrate selected calls.

The deployed inverse-rank score uses rank-conditional tails in
:mod:`vdjmatch.evalue.neighborhood`.
"""
from pathlib import Path
import math
import sys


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
    sources.update(calibration=package / 'runner' / 'calibration.py',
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


def apply_calibration(frame, calibration, *, input_manifest=None):
    """Apply a frozen cutoff without reading query labels or refitting it.

    Input scores remain ranking evidence; only call_score represents an accepted
    call. No-score queries and rejected candidates are no_supported_match, not
    proven nonbinders. Bound recipes require a matching producer manifest;
    callers of generic unbound recipes own their scorer/reference compatibility.
    """
    import polars as pl
    if 'pipeline_binding' in calibration:
        if input_manifest is None:
            raise ValueError('pipeline binding requires --input-manifest')
        if pipeline_binding(input_manifest) != calibration['pipeline_binding']:
            raise ValueError('pipeline binding does not match score producer manifest')
        if calibration.get('score_column','score') not in _bound_score_columns(calibration['pipeline_binding']) or calibration.get('comparison') != '>=':
            raise ValueError('pipeline binding requires the final higher-is-better kernel score')
    score_column=calibration.get('score_column','score')
    if not isinstance(score_column,str) or not score_column.strip():
        raise ValueError('score_column must name a numeric input column')
    if missing := {'query_id', score_column} - set(frame.columns):
        raise ValueError('missing columns: ' + ', '.join(sorted(missing)))
    if {'call_score', 'call_status'} & set(frame.columns):
        raise ValueError('call output columns already exist')
    if frame['query_id'].null_count() or frame['query_id'].n_unique() != frame.height:
        raise ValueError('query_id must be unique and non-null; reduce candidate labels first')
    scores = frame[score_column].cast(pl.Float64)
    if not scores.drop_nulls().is_finite().all():
        raise ValueError('non-null scores must be finite; use null for no evidence')
    action, cutoff = calibration.get('action'), calibration.get('cutoff')
    comparison = calibration.get('comparison')
    if comparison not in ('>=', '<='):
        raise ValueError('calibration comparison must be >= or <=')
    if action == 'abstain_all':
        if cutoff is not None:
            raise ValueError('abstain_all requires a null cutoff')
        accepted = pl.Series('accepted', [False] * frame.height, dtype=pl.Boolean)
    elif action == 'apply_cutoff':
        if isinstance(cutoff, bool) or not isinstance(cutoff, (int, float)) or not math.isfinite(cutoff):
            raise ValueError('apply_cutoff requires a finite numeric cutoff')
        accepted = (scores >= cutoff if comparison == '>=' else scores <= cutoff).fill_null(False)
    else:
        raise ValueError('calibration action must be apply_cutoff or abstain_all')
    return frame.with_columns(
        pl.when(accepted).then(scores).otherwise(None).alias('call_score'),
        pl.when(accepted).then(pl.lit('accepted')).otherwise(pl.lit('no_supported_match')).alias('call_status'))



def null_tail_probabilities(frame, nulls, *, higher_is_better=True, score_column="score"):
    """Load numerical code only after the CLI has set its thread budgets."""
    from ..evalue.directional import null_tail_probabilities as compute

    return compute(frame, nulls, higher_is_better=higher_is_better, score_column=score_column)


def fit_ordered_calls(frame, target_fpr, confidence, *, higher_is_better=True,
                      score_column='score'):
    """Use the largest allowed binomial count, then reject the boundary tie."""
    import numpy as np
    import polars as pl
    from scipy.stats import binom

    if not math.isfinite(target_fpr) or not 0 <= target_fpr < 1:
        raise ValueError('target-fpr must be finite and in [0, 1)')
    if not math.isfinite(confidence) or not 0 < confidence < 1:
        raise ValueError('confidence must be finite and in (0, 1)')
    required = {'query_id', score_column, 'outcome', 'null_source'}
    if missing := required - set(frame.columns):
        raise ValueError('missing columns: ' + ', '.join(sorted(missing)))
    if not frame.height or not (frame['outcome'] == 'null').fill_null(False).all():
        raise ValueError('calibration requires at least one query and only null outcomes')
    sources = frame['null_source'].cast(pl.String).unique()
    if len(sources) != 1 or not sources[0] or not sources[0].strip():
        raise ValueError('calibration requires one declared null source')

    size = frame.height
    rejected_risk = 1 - confidence
    low, high = -1, size
    while high - low > 1:
        middle = (low + high) // 2
        # Evaluate the smaller tail to avoid rounding probabilities near one.
        if confidence <= 0.5:
            qualifies = binom.sf(middle, size, target_fpr) >= confidence
        else:
            qualifies = binom.cdf(middle, size, target_fpr) <= rejected_risk
        if qualifies:
            low = middle
        else:
            high = middle
    allowed = low if low >= 0 else None

    scores = frame[score_column].cast(pl.Float64).drop_nulls().to_numpy()
    if not np.isfinite(scores).all():
        raise ValueError('non-null scores must be finite; use null for no evidence')
    sign = 1 if higher_is_better else -1
    boundary, cutoff = None, None
    at_abstention = allowed is not None and allowed >= len(scores)
    if allowed is not None:
        if at_abstention:
            cutoff = -sign * sys.float_info.max
        else:
            index = len(scores) - allowed - 1
            boundary = sign * float(np.partition(sign * scores, index)[index])
            first_accepted = math.nextafter(boundary, sign * math.inf)
            if math.isfinite(first_accepted):
                cutoff = first_accepted
    recipe = dict(
        status='ordered_null_calibration', score_column=score_column,
        action='apply_cutoff' if cutoff is not None else 'abstain_all',
        comparison='>=' if higher_is_better else '<=', cutoff=cutoff,
        strict_boundary=boundary, boundary_at_abstention=at_abstention,
        target_null_query_call_rate=target_fpr, confidence=confidence,
        allowed_calibration_calls=allowed,
        empirical_E_cutoff=allowed / size if allowed is not None else None,
        binomial_violation_bound=(0.0 if allowed is None else
                                  float(binom.cdf(allowed, size, target_fpr))),
        binomial_confidence_bound=(1.0 if allowed is None else
                                   float(binom.sf(allowed, size, target_fpr))),
        limitations=('The bound assumes IID draws from the declared null and a complete '
                     'score, reference and winning-label rule fixed before calibration.'),
    )
    applied = apply_calibration(frame, recipe)
    calls = int((applied['call_status'] == 'accepted').sum())
    recipe['nulls'] = [dict(source=sources[0], queries=size, calls=calls, call_rate=calls / size)]
    return recipe


def _source(directory):
    from hashlib import sha256 as digest_bytes
    import json
    import polars as pl
    from ..db.cache import sha256

    manifest_path = directory / "manifest.json"
    maxima_path = directory / "maxima.tsv"
    targets_path = directory / "targets.tsv"
    source = manifest_path.read_bytes()
    manifest = json.loads(source)
    if not isinstance(manifest, dict) or not isinstance(manifest.get("inputs_sha256"), dict):
        raise ValueError("incomplete score manifest")
    if (manifest.get("species") not in ("mouse", "human") or "withholding_folds" in manifest
            or "withhold_peptides" in manifest.get("inputs_sha256", {})):
        raise ValueError("ordered VDJmatch calibration requires ordinary score populations")
    if not isinstance(manifest.get("score_geometry"), dict) or not manifest["score_geometry"]:
        raise ValueError("score manifest lacks the scoring geometry; regenerate the score directory before calibration")
    try:
        keys = ("score_geometry", "species", "exact_hits_excluded", "reference_keys", "region_weights", "competitive_rule",
                "software", "v_loop_model_sha256", "source_sha256")
        binding = {key: manifest[key] for key in keys}
        if "neighborhood" in binding["competitive_rule"]:
            binding["score_sources_sha256"] = manifest["score_sources_sha256"]
        binding["locus"] = manifest.get("locus", "paired")
        binding["reference_population"] = manifest.get("reference_population", "curated-benchmark")
        binding["tie_policy"] = manifest.get("tie_policy", "abstain")
        if binding["tie_policy"] != "abstain":
            raise ValueError("unknown VDJmatch tie policy")
        if binding["locus"] not in ("paired", "TRA", "TRB") or binding["reference_population"] not in (
                "curated-benchmark", "all-valid"):
            raise ValueError("unknown VDJmatch locus or reference population")
        binding["reference_sha256"] = manifest["inputs_sha256"]["reference"]
        query_input_sha256 = manifest["inputs_sha256"]["queries"]
        signed = {manifest_path: digest_bytes(source).hexdigest()}
        for path in (maxima_path, targets_path):
            signed[path] = sha256(path)
            if signed[path] != manifest["outputs_sha256"][path.name]:
                raise ValueError(f"{path.name} differs from its score manifest")
        binding["target_axis_sha256"] = manifest["outputs_sha256"][targets_path.name]
    except (KeyError, TypeError) as exc:
        raise ValueError("incomplete score manifest") from exc
    if not isinstance(binding["exact_hits_excluded"], bool):
        raise ValueError("score manifest must declare its exact-hit policy")
    columns = {"query_id": pl.String, "target": pl.String, "maximum": pl.Float64,
               "score": pl.Float64, "tied": pl.Boolean}
    frame = pl.read_csv(maxima_path, separator="\t", infer_schema_length=0, schema_overrides=columns)
    if set(columns) - set(frame.columns):
        raise ValueError("score maxima require the complete winner and tie columns")
    if frame.height != manifest.get("queries"):
        raise ValueError("maxima row count differs from its score manifest")
    score, maximum, tied = (frame[column] for column in ("score", "maximum", "tied"))
    supported = score.is_not_null()
    # A tie abstains. The literal nearest-hit rescue was a property of the competitive
    # winner selection and went with it.
    resolved = pl.Series([False] * frame.height, dtype=pl.Boolean)
    if (tied.null_count() or not (tied & supported).equals(resolved)
            or not frame["target"].is_not_null().equals(supported)
            or not maximum.is_not_null().equals(tied | supported)
            or not maximum.drop_nulls().is_finite().all()
            or not score.filter(supported).equals(maximum.filter(supported))):
        raise ValueError("maxima must preserve unsupported queries and exact winner ties")
    return frame, binding, manifest.get("null_source"), query_input_sha256, signed


def _calibrate(queries, binding, nulls, null_binding, source, target_fpr, confidence):

    if binding != null_binding:
        differing = sorted(key for key in binding.keys() | null_binding.keys()
                           if binding.get(key) != null_binding.get(key))
        raise ValueError("query and null VDJmatch inputs must match in locus, reference, model, scorer, "
                         f"tie and exact-hit policy (differing fields: {', '.join(differing)})")
    if not source or "null_source" not in nulls.columns or set(nulls["null_source"]) != {source}:
        raise ValueError("null population must match its score --null-source declaration")
    recipe = fit_ordered_calls(nulls, target_fpr, confidence)
    accepted = apply_calibration(queries, recipe)
    calls, tails = null_tail_probabilities(accepted, nulls)
    import polars as pl

    # BLAST's E: the expected number of chance hits scoring at least this well. Here the
    # chance population is the declared null, so the inclusive tail count divided by the
    # number of null queries is that expectation directly, with no asymptotic form in
    # between. Ties and unsupported queries stay in the denominator.
    evalue = (tails["null_tail_count"].cast(pl.Float64)
              / tails["null_queries"].cast(pl.Float64)).alias("evalue")
    return calls.with_columns(tails["null_queries"], tails["null_tail_count"], evalue), recipe
