"""Fit a strict whole-query cutoff on one independent null sample."""
from pathlib import Path
from ..runner.calibration import fit_ordered_calls as fit_ordered_calls


def register(subparsers):
    parser = subparsers.add_parser(
        'calibrate-ordered-calls', help='fit a whole-query cutoff with order-statistic false-call control')
    parser.add_argument('cases', help='TSV: query_id, score, outcome=null, null_source')
    parser.add_argument('--target-fpr', type=float, required=True)
    parser.add_argument('--confidence', type=float, required=True)
    parser.add_argument('--lower-is-better', action='store_true')
    parser.add_argument('--score-column', default='score')
    parser.add_argument('--input-manifest', help='optional score producer manifest to bind to the recipe')
    parser.add_argument('--output', required=True, help='calibration recipe JSON')
    parser.set_defaults(func=main)


def main(args):
    import json
    from .calibration import _bound_score_columns, pipeline_binding
    from ..db.cache import sha256
    from ..io.airr import _read_table

    cases, output = Path(args.cases), Path(args.output)
    manifest = Path(args.input_manifest) if args.input_manifest else None
    inputs = {cases.resolve()}
    if manifest is not None:
        inputs.add(manifest.resolve())
    if output.resolve() in inputs:
        raise ValueError('output must not overwrite inputs')
    recipe = fit_ordered_calls(_read_table(cases), args.target_fpr, args.confidence,
                               higher_is_better=not args.lower_is_better,
                               score_column=args.score_column)
    recipe['input_sha256'] = sha256(cases)
    if manifest is not None:
        binding = pipeline_binding(json.loads(manifest.read_text()))
        if args.lower_is_better or args.score_column not in _bound_score_columns(binding):
            raise ValueError('pipeline binding requires its final higher-is-better kernel score')
        recipe['pipeline_binding'] = binding
        recipe['input_manifest_sha256'] = sha256(manifest)
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(json.dumps(recipe, indent=2, allow_nan=False) + '\n')
    return 0
