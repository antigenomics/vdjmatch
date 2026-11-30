import json

import polars as pl
import pytest

from vdjmatch.cli.paired_vx_evalue import _source, main
from vdjmatch.db.cache import sha256


def score_directory(directory, scores, *, null_source=None, excluded=False):
    directory.mkdir()
    frame = pl.DataFrame({
        "query_id": [f"{i:02d}" for i in range(len(scores))],
        "target": ["pMHC" if score is not None else None for score in scores],
        "maximum": scores, "score": scores, "tied": [False] * len(scores),
    })
    if null_source:
        frame = frame.with_columns(outcome=pl.lit("null"), null_source=pl.lit(null_source))
    else:
        # A finite diagnostic maximum on an abstaining query contributes no call.
        frame = frame.with_columns(tied=pl.col("score").is_null(),
                                   maximum=pl.col("score").fill_null(9.0))
    frame.write_csv(directory / "maxima.tsv", separator="\t")
    (directory / "targets.tsv").write_text("target\tmhc_class\npMHC\tMHCI\n")
    manifest = dict(
        inputs_sha256=dict(reference="reference", queries=directory.name),
        outputs_sha256={name: sha256(directory / name) for name in ("maxima.tsv", "targets.tsv")},
        species="mouse", exact_hits_excluded=excluded, reference_keys=1,
        v_loop_model_sha256="model", source_sha256="scorer", region_weights={"cdr1": 1},
        competitive_rule={"margin": 6}, software={"vdjmatch": "test"}, queries=len(scores),
        null_source=null_source,
    )
    (directory / "manifest.json").write_text(json.dumps(manifest))


def test_bound_evalue_round_trip_and_rejects_exact_policy_mismatch(tmp_path):
    from types import SimpleNamespace

    nulls, queries, excluded = (tmp_path / name for name in ("nulls", "queries", "excluded"))
    score_directory(nulls, [10, 9, 8, 8, 7, None, None, None, None, None], null_source="generated")
    score_directory(queries, [9, 8, None])
    score_directory(excluded, [9, 8, None], excluded=True)
    args = SimpleNamespace(queries=queries, null_dir=nulls, output_prefix=tmp_path / "out",
                           target_fpr=.5, confidence=.75)
    assert main(args) == 0
    result = pl.read_csv(tmp_path / "out.calls.tsv", separator="\t", schema_overrides={"query_id": pl.String})
    assert result["query_id"].to_list() == ["00", "01", "02"]
    assert result["E_null"].to_list() == [.2, .4, 0.]
    assert result["null_tail_count"].to_list() == [2, 4, 0]
    assert result["call_score"].to_list() == [9., None, None]
    manifest = json.loads((tmp_path / "out.manifest.json").read_text())
    assert manifest["calibration"]["empirical_E_cutoff"] == .3
    assert manifest["accepted"] == 1
    assert not manifest["calibration_bank_replayed"]
    args.queries = excluded
    with pytest.raises(ValueError, match="exact-hit policy"):
        main(args)


def test_bound_evalue_rejects_tampered_export_and_fold_input(tmp_path):
    source = tmp_path / "sample"
    score_directory(source, [9, 8, None])
    manifest = source / "manifest.json"
    original = json.loads(manifest.read_text())
    manifest.write_text(json.dumps(original | {"inputs_sha256": {"reference": "reference"}}))
    with pytest.raises(ValueError, match="incomplete paired-vx-base manifest"):
        _source(source)
    manifest.write_text(json.dumps(original))
    with (source / "maxima.tsv").open("a") as handle:
        handle.write("\n")
    with pytest.raises(ValueError, match="maxima.tsv differs"):
        _source(source)
    manifest.write_text(json.dumps(json.loads(manifest.read_text()) | {"withholding_folds": 1}))
    with pytest.raises(ValueError, match="ordinary score"):
        _source(source)


def test_literal_tie_calibration_binds_the_complete_call_policy(tmp_path):
    from vdjmatch.cli.paired_vx_evalue import _calibrate

    null = tmp_path / "null"
    strict = tmp_path / "strict"
    score_directory(null, [-24, None, -21], null_source="generated")
    score_directory(strict, [-24, None, -21], null_source="generated")
    path = null / "maxima.tsv"
    table = pl.read_csv(path, separator="\t").with_columns(
        maximum=pl.Series([-24., -25., -21.]),
        tied=pl.Series([True, True, False]),
        tie_resolved=pl.Series([True, False, False]),
        literal_target=pl.Series(["pMHC", "pMHC", None]),
    )
    table.write_csv(path, separator="\t")
    manifest_path = null / "manifest.json"
    manifest = json.loads(manifest_path.read_text())
    manifest.update(tie_policy="literal", literal_tie_min_score=-24)
    manifest["outputs_sha256"][path.name] = sha256(path)
    manifest_path.write_text(json.dumps(manifest))
    frame, binding, source, *_ = _source(null)
    assert frame["score"].to_list() == [-24, None, -21] and binding["tie_policy"] == "literal"
    _, strict_binding, *_ = _source(strict)
    with pytest.raises(ValueError, match="tie and exact-hit policy"):
        _calibrate(frame, binding, frame, strict_binding, source, .01, .95)


def test_neighborhood_cli_binds_the_rule_for_complete_query_calibration(tmp_path, capsys):
    from pathlib import Path
    from zipfile import ZipFile

    import numpy as np

    from vdjmatch.cli.__main__ import main as cli

    examples = Path(__file__).resolve().parents[2] / "examples" / "inputs"
    reference = tmp_path / "reference.zip"
    with ZipFile(reference, "w") as archive:
        archive.write(examples / "reference.tsv", "vdjdb.txt")
    command = ["vx-base", str(examples / "cohort" / "sample_a.tsv"), "--vdjdb", str(reference),
               "--species", "human", "--locus", "TRB", "--threads", "1"]
    assert cli([*command, "--neighborhood", "hard", "--output-dir", str(tmp_path / "query")]) == 0
    for arm in ("hard", "early"):
        assert cli([*command, "--neighborhood", arm, "--output-dir", str(tmp_path / arm),
                    "--maxima-only", "--null-source", "synthetic"]) == 0
        assert not (tmp_path / arm / "base.npz").exists()
    full, binding, *_ = _source(tmp_path / "query")
    compact, compact_binding, *_ = _source(tmp_path / "hard")
    assert binding == compact_binding
    assert full["score"].equals(compact["score"])
    assert full["score"].to_list() == pytest.approx([np.log2(3)] * 2)
    assert (full["target"].str.contains("DEMO_A")).all()
    assert binding["competitive_rule"]["neighborhood"] == "hard"
    assert "vdjmatch.evalue.neighborhood" in binding["score_sources_sha256"]
    calibrated = ["vx-evalue", str(tmp_path / "query"), "--target-fpr", ".5", "--confidence", ".75",
                  "--output-prefix", str(tmp_path / "calibrated"), "--null-dir"]
    assert cli([*calibrated, str(tmp_path / "hard")]) == 0
    calls = pl.read_csv(tmp_path / "calibrated.calls.tsv", separator="\t")
    assert calls["E_null"].to_list() == [1., 1.]
    with pytest.raises(SystemExit) as error:
        cli([*calibrated, str(tmp_path / "early")])
    assert error.value.code == 2
    assert "query and null vX inputs must match" in capsys.readouterr().err


def test_neighborhood_source_exact_masks_target_and_control_on_fixed_axes(tmp_path):
    from pathlib import Path
    from zipfile import ZipFile

    import numpy as np

    from vdjmatch.cli.__main__ import main as cli

    examples = Path(__file__).resolve().parents[2] / "examples" / "inputs"
    reference = tmp_path / "reference.zip"
    records = pl.read_csv(examples / "reference.tsv", separator="\t").with_columns(
        pl.when(pl.col("epitope").eq("DEMO_B")).then(pl.lit("synthetic-DEMO_A0"))
        .otherwise(pl.col("reference_id")).alias("reference_id")
    )
    shared = records.filter(gene="TRB", reference_id="synthetic-DEMO_A1").with_columns(
        complex_id=pl.lit("other-complex"), reference_id=pl.lit("synthetic-DEMO_A0"),
    )
    with ZipFile(reference, "w") as archive:
        archive.writestr("vdjdb.txt", pl.concat([records, shared]).write_csv(separator="\t"))
    command = ["vx-base", str(examples / "cohort" / "sample_a.tsv"), "--vdjdb", str(reference),
               "--species", "human", "--locus", "TRB", "--threads", "1", "--neighborhood", "early"]
    full, masked = tmp_path / "full", tmp_path / "masked"
    assert cli([*command, "--output-dir", str(full)]) == 0
    assert cli([*command, "--exclude-source-exact", "synthetic-DEMO_A0", "--output-dir", str(masked)]) == 0
    for name in ("targets.tsv", "memberships.tsv"):
        assert (full / name).read_bytes() == (masked / name).read_bytes()
    with np.load(full / "base.npz") as before, np.load(masked / "base.npz") as after:
        a, b = before["base"], after["base"]
        assert b[0, 0] < a[0, 0]  # The source-only exact DEMO_A hit is absent.
        assert b[0, 1] > a[0, 1]  # The same hit is also masked in the DEMO_B control.
        np.testing.assert_array_equal(a[1], b[1])  # The shared hit has independent support.
    _, binding, *_ = _source(masked)
    assert binding["reference_keys"] == 4
    assert binding["competitive_rule"]["exact_only_source"] == "synthetic-DEMO_A0"
