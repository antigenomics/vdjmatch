"""Tie-aware empirical thresholds for one winning-label decision per query.

Inputs are final evidence, not predictions generated here. Null sources retain separate
query denominators. This reduction does not establish out-of-sample biological confidence.
"""
from pathlib import Path
import math
from ..replay.stem4_binding import (
    PAIRED_STATISTIC as PAIRED_STATISTIC,
    paired_call_event as paired_call_event,
    paired_pipeline_sources as paired_pipeline_sources,
    _bound_score_columns as _bound_score_columns,
    pipeline_binding as pipeline_binding,
)
from ..runner.calibration import apply_calibration as apply_calibration
from ..runner.calibration import null_tail_probabilities as null_tail_probabilities




def register(subparsers):
    parser = subparsers.add_parser('calibrate-calls', help='empirical any-call rate cutoffs, distinct from per-query k/N tails')
    parser.add_argument('cases', help='TSV: query_id, score, outcome, null_source')
    parser.add_argument('--target-fpr', type=float, required=True)
    parser.add_argument('--lower-is-better', action='store_true')
    parser.add_argument('--score-column',default='score',help='numeric selected-score column; frozen in the recipe')
    parser.add_argument('--input-manifest', help='optional score producer manifest; freeze its pipeline binding')
    parser.add_argument('--output-prefix', required=True)
    parser.set_defaults(func=main)
    apply = subparsers.add_parser('apply-call-calibration', help='reject independent query calls using a frozen empirical cutoff')
    apply.add_argument('cases', help='TSV: unique query_id and score; other columns are preserved evidence')
    apply.add_argument('--calibration', required=True, help='matching scorer/reference calibrate-calls JSON')
    apply.add_argument('--input-manifest', help='score producer manifest; required for a pipeline-bound recipe')
    apply.add_argument('--null-cases', help='original calibrate-calls input, hash-bound to the frozen recipe; add per-query null tails')
    apply.add_argument('--output', required=True)
    apply.set_defaults(func=apply_main)
    return parser



def apply_main(args):
    import json
    from ..db.cache import sha256
    from ..io.airr import read_table
    recipe = Path(args.calibration)
    frozen = json.loads(recipe.read_text())
    input_manifest_path = Path(args.input_manifest) if getattr(args,'input_manifest',None) else None
    input_manifest = json.loads(input_manifest_path.read_text()) if input_manifest_path else None
    out = apply_calibration(read_table(args.cases), frozen, input_manifest=input_manifest)
    null_path = Path(args.null_cases) if getattr(args,'null_cases',None) else None
    tails = None
    if null_path is not None:
        if sha256(null_path) != frozen.get('input_sha256'):
            raise ValueError('null cases must match the frozen calibration input hash')
        nulls = read_table(null_path)
        out,tails = null_tail_probabilities(out,nulls.filter(nulls['outcome']=='null'),
            higher_is_better=frozen['comparison']=='>=',score_column=frozen.get('tail_column', frozen.get('score_column','score')))
    target = Path(args.output)
    manifest_path = Path(str(target)+'.manifest.json')
    tail_path=Path(str(target)+'.null-tails.tsv')
    inputs={Path(args.cases).resolve(),recipe.resolve()} | ({null_path.resolve()} if null_path else set())
    if input_manifest_path is not None:
        inputs.add(input_manifest_path.resolve())
    if {target.resolve(),manifest_path.resolve(),tail_path.resolve()} & inputs:
        raise ValueError('output must not overwrite inputs')
    target.parent.mkdir(parents=True, exist_ok=True)
    out.write_csv(target, separator='\t')
    if tails is not None:
        tails.write_csv(tail_path,separator='\t')
    accepted = int((out['call_status'] == 'accepted').sum())
    manifest = {'input_sha256': sha256(Path(args.cases)), 'calibration_sha256': sha256(recipe),
        'queries': out.height, 'accepted_calls': accepted, 'rejected_queries': out.height-accepted,
        'no_score_queries': out[frozen.get('score_column','score')].null_count(), 'query_labels_used': False,
        'score_column':frozen.get('score_column','score'),
        **({'pipeline_binding':frozen['pipeline_binding'], 'input_manifest_sha256':sha256(input_manifest_path)}
           if 'pipeline_binding' in frozen else {}),
        **({'null_cases_sha256':sha256(null_path),'null_tail_table_sha256':sha256(tail_path),
            'P_definition':'max source (k+1)/(N+1), including ties and no-hit null queries; exchangeability-conditional rank P, no-score P1',
            'E_definition':'max source k/N, observed false calls per query at the given score; no-score E0; not biological binding probability',
            'tail_selection':'same frozen score and winning-label pipeline required; source-specific tails exported separately'} if tails is not None else {}),
        'interpretation': 'Rejected evidence means no supported VDJdb match, not biological nonbinding. Input scores and metadata remain evidence, not accepted calls.',
        'limitations': 'The frozen cutoff must match the entire scorer/reference/geometry/selection pipeline. No biological probability or out-of-sample null-rate guarantee.'}
    manifest_path.write_text(json.dumps(manifest, indent=2, allow_nan=False)+'\n')
    return 0


def operating_points(frame, target_fpr, *, higher_is_better=True):
    """Select the most permissive tied cutoff meeting every empirical null-source rate.

    ``outcome`` is correct/incorrect for labelled reference queries and null for null
    queries. Null score means abstention and stays in all denominators. Correctness
    describes the single winning label; callers must resolve ambiguity before input.
    Labelled queries are optional; null-only fitting leaves recall unavailable.
    """
    import numpy as np
    import polars as pl

    if not math.isfinite(target_fpr) or not 0 <= target_fpr < 1:
        raise ValueError('target-fpr must be finite and in [0, 1)')
    required = {'query_id', 'score', 'outcome', 'null_source'}
    if missing := required - set(frame.columns):
        raise ValueError('missing columns: ' + ', '.join(sorted(missing)))
    if frame['query_id'].null_count() or frame['query_id'].n_unique() != frame.height:
        raise ValueError('query_id must be unique and non-null; reduce candidate labels first')
    if frame['outcome'].null_count() or not frame['outcome'].is_in(['correct', 'incorrect', 'null']).all():
        raise ValueError('outcome must be correct, incorrect or null')
    frame = frame.with_columns(pl.col('score').cast(pl.Float64))
    if not frame['score'].drop_nulls().is_finite().all():
        raise ValueError('non-null scores must be finite; use null for no call')
    if frame.filter((pl.col('outcome') == 'correct') & pl.col('score').is_null()).height:
        raise ValueError('a correct winning label requires a score')
    null = frame.filter(pl.col('outcome') == 'null')
    labelled = frame.filter(pl.col('outcome') != 'null')
    if not null.height:
        raise ValueError('null queries are required')
    if null['null_source'].null_count() or null['null_source'].cast(pl.String).str.strip_chars().eq('').any():
        raise ValueError('every null query requires a nonempty null_source')
    sign = 1 if higher_is_better else -1
    cuts = np.unique(sign * frame['score'].drop_nulls().to_numpy())[::-1]

    def counts(part):
        scores = np.sort(sign * part['score'].drop_nulls().to_numpy())
        return np.r_[0, len(scores) - np.searchsorted(scores, cuts, side='left')]

    correct = counts(labelled.filter(pl.col('outcome') == 'correct'))
    incorrect = counts(labelled.filter(pl.col('outcome') == 'incorrect'))
    eligible = np.ones(len(cuts) + 1, dtype=bool)
    sources = []
    empirical_expected = np.zeros(len(cuts) + 1, dtype=float)
    for source in sorted(null['null_source'].unique().to_list()):
        part = null.filter(pl.col('null_source') == source)
        calls = counts(part)
        eligible &= calls / part.height <= target_fpr
        empirical_expected = np.maximum(empirical_expected, calls / part.height)
        sources.append((source, part.height, calls))
    selected = int(np.flatnonzero(eligible)[-1])
    cutoff = None if selected == 0 else float(sign * cuts[selected - 1])
    precision = np.divide(correct, correct + incorrect, out=np.full(len(correct), np.nan),
                          where=(correct + incorrect) > 0)
    result = {
        'status': 'empirical_calibration_only',
        'action': 'abstain_all' if selected == 0 else 'apply_cutoff',
        'cutoff': cutoff, 'comparison': '>=' if higher_is_better else '<=',
        'target_null_query_call_rate': target_fpr,
        'vdjdb_queries': labelled.height,
        'correct_calls': int(correct[selected]), 'incorrect_calls': int(incorrect[selected]),
        'vdjdb_correct_call_recall': float(correct[selected] / labelled.height) if labelled.height else None,
        'vdjdb_call_precision': float(precision[selected]) if np.isfinite(precision[selected]) else None,
        'no_score_queries': frame['score'].null_count(),
        'empirical_E_false_calls_per_query': float(empirical_expected[selected]),
        'E_definition': ('Maximum observed null-source any-call tail after winning-label selection; '
                         'expected false calls per query under the supplied null populations. '
                         'For Q queries at a common cutoff, empirical expected false calls = Q * E. '
                         'Not a finite-sample upper confidence bound, Poisson neighbour E, '
                         'test-martingale e-value or biological specificity probability.'),
        'nulls': [{'source': s, 'queries': n, 'calls': int(c[selected]),
                  'call_rate': float(c[selected] / n)} for s, n, c in sources],
    }
    # A long flat table keeps each null mechanism and denominator explicit.
    base = pl.DataFrame({
        'cutoff': pl.Series([None, *(sign * cuts).tolist()], dtype=pl.Float64),
        'action': ['abstain_all', *(['apply_cutoff'] * len(cuts))],
        'eligible': eligible, 'selected': np.arange(len(eligible)) == selected,
        'correct_calls': correct, 'incorrect_calls': incorrect,
        'vdjdb_queries': [labelled.height] * len(eligible),
        'vdjdb_correct_call_recall': (correct / labelled.height if labelled.height else
            pl.Series([None] * len(eligible), dtype=pl.Float64)),
        'vdjdb_call_precision': pl.Series(precision).fill_nan(None),
        'empirical_E_false_calls_per_query': empirical_expected,
    })
    curve = pl.concat([base.with_columns(
        pl.lit(s).alias('null_source'), pl.lit(n).alias('null_queries'),
        pl.Series('null_calls', c), pl.Series('null_query_call_rate', c / n))
        for s, n, c in sources])
    return result, curve


def main(args):
    import json
    from ..db.cache import sha256
    from ..io.airr import read_table

    frame=read_table(args.cases)
    score_column=getattr(args,'score_column','score')
    input_manifest_path=Path(args.input_manifest) if getattr(args,'input_manifest',None) else None
    binding=None
    if input_manifest_path is not None:
        binding=pipeline_binding(json.loads(input_manifest_path.read_text()))
        if score_column not in _bound_score_columns(binding) or args.lower_is_better:
            raise ValueError('pipeline binding requires its final higher-is-better kernel score')
    if score_column not in frame.columns:
        raise ValueError('missing score column: '+score_column)
    result, curve = operating_points(frame.with_columns(frame[score_column].alias('score')), args.target_fpr,
                                    higher_is_better=not args.lower_is_better)
    result['score_column']=score_column
    result['input_sha256'] = sha256(Path(args.cases))
    if binding is not None:
        result['pipeline_binding']=binding
        result['input_manifest_sha256']=sha256(input_manifest_path)
    result['limitations'] = ('Empirical rates on supplied query populations; not independent validation '
                            'or biological specificity probability. Bind source/scorer/reference identities '
                            'before recommending or applying this cutoff to another run.')
    prefix = Path(args.output_prefix)
    if input_manifest_path is not None:
        outputs={Path(str(prefix)+suffix).resolve() for suffix in ('.operating_points.tsv','.calibration.json')}
        if outputs & {Path(args.cases).resolve(),input_manifest_path.resolve()}:
            raise ValueError('output must not overwrite binding inputs')
    prefix.parent.mkdir(parents=True, exist_ok=True)
    curve.write_csv(str(prefix) + '.operating_points.tsv', separator='\t')
    Path(str(prefix) + '.calibration.json').write_text(json.dumps(result, indent=2, allow_nan=False) + '\n')
    return 0
