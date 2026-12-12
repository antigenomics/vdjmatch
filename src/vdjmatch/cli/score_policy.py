"""Compatibility imports for the reference policy reducer."""
from pathlib import Path

from ..evalue.score_policy import FAST_ROUTES, apply_reference_policy

__all__ = ["FAST_ROUTES", "apply_reference_policy"]


def main(a):
    import json
    from ..io.airr import _read_table
    from ..db.cache import sha256
    from ..runner.annotation import _validate_output_paths
    model = Path(a.policy).resolve()
    companion = model.parent/'manifest.json'
    info = json.loads(companion.read_text())
    if info.get('reference_model_asset') is not True or info.get('no_benchmark_inputs') is not True or info.get('outputs_sha256',{}).get(model.name)!=sha256(model):
        raise ValueError('policy must match a frozen reference-only model manifest')
    prefix = _validate_output_paths(a.output_prefix,[a.scores,model,companion])
    before = {str(Path(p).resolve()):sha256(Path(p)) for p in (a.scores,model,companion)}
    scores = _read_table(a.scores)
    policy = _read_table(model)
    result = apply_reference_policy(scores,policy,original_column=a.original_column)
    if any(sha256(Path(p))!=h for p,h in before.items()):
        raise ValueError('policy or score input changed during selection')
    prefix.parent.mkdir(parents=True,exist_ok=True)
    output = Path(str(prefix)+'.scores.tsv')
    result.write_csv(output,separator='\t')
    Path(str(prefix)+'.manifest.json').write_text(json.dumps(dict(
        input_sha256=before,output_sha256={output.name:sha256(output)},rows=result.height,
        original_column=a.original_column,experimental=True,default_changed=False,
        labels_used=False,calibration_status='raw continuous selection only; component P/E/posteriors do not transfer',
        policy=('frozen V/core-exact3 classes: V, joint/V conditional motif, or joint; '
            'unsupported, unavailable and paired routes retain configured default; legacy classes retain their recipe'
            if set(policy['reference_class']) & set(FAST_ROUTES) else
            'frozen reference classes select V or complete conditional rank; otherwise original')),indent=2)+'\n')
    return 0
