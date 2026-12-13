import json

import polars as pl
import pytest

from vdjmatch.cli.blast import _source, main
from vdjmatch.db.cache import sha256


def test_score_winners_and_blast_keep_adjacent_binary64_values(tmp_path):
    import numpy as np
    from vdjmatch.cli.blast import _write_calls
    from vdjmatch.runner.scoring import _collect_neighborhood

    low, high = 1.0, np.nextafter(1.0, np.inf)
    queries = pl.DataFrame({"query_id": ["higher", "lower", "tie", "unplaced"]})
    scores = np.array([[low, high], [low, -np.inf], [high, high], [-np.inf, -np.inf]])
    blocks = [(np.arange(len(scores)), scores)]
    base, calls = _collect_neighborhood(queries, blocks, ["A", "B"], None, maxima_only=False)
    _, maxima = _collect_neighborhood(queries, blocks, ["A", "B"], None, maxima_only=True)
    np.testing.assert_array_equal(base, scores)
    assert calls.equals(maxima)
    assert calls["target"].to_list() == ["B", "A", None, None]
    assert calls["tied"].to_list() == [False, False, True, False]

    directory = tmp_path / "ordinary"
    score_directory(directory, [high, low, None, None])
    path = directory / "maxima.tsv"
    calls.write_csv(path, separator="\t")
    manifest_path = directory / "manifest.json"
    manifest = json.loads(manifest_path.read_text())
    manifest["outputs_sha256"][path.name] = sha256(path)
    manifest_path.write_text(json.dumps(manifest))
    restored, *_ = _source(directory)
    assert restored["score"].to_list() == [high, low, None, None]
    assert restored["maximum"].to_list() == [high, low, high, None]
    tabular = tmp_path / "calls.tsv"
    _write_calls(restored.with_columns(pl.col("score").alias("evalue")), tabular, "6", {})
    assert [float(line.split("\t")[2]) for line in tabular.read_text().splitlines()[:2]] == [high, low]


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
        score_geometry={"matrix": "vdjam"}, species="mouse", exact_hits_excluded=excluded, reference_keys=1,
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
    assert result["E_null"].to_list() == [.2, .4, .2]
    assert result["null_tail_count"].to_list() == [2, 4, 2]
    assert result["call_score"].to_list() == [9., None, None]
    manifest = json.loads((tmp_path / "out.manifest.json").read_text())
    assert manifest["calibration"]["empirical_E_cutoff"] == .3
    assert manifest["accepted"] == 1
    assert not manifest["calibration_bank_replayed"]
    args.queries = excluded
    with pytest.raises(ValueError, match="exact-hit policy"):
        main(args)


def test_null_ties_contribute_to_boundary_and_tail_but_cannot_be_called():
    from vdjmatch.runner.calibration import _calibrate
    cases = pl.DataFrame(dict(query_id=range(10), outcome=["null"]*10, null_source=["test"]*10,
                              maximum=list(range(10)), tied=[False]*9+[True], score=[*range(9), None]))
    calls, recipe = _calibrate(cases, {}, cases, {}, "test", .5, .75)
    assert recipe["strict_boundary"] == 6
    assert calls["null_tail_count"][-2:].to_list() == [2, 1]
    assert calls["call_score"][-2:].to_list() == [8, None]


def test_bound_evalue_rejects_tampered_export_and_fold_input(tmp_path):
    source = tmp_path / "sample"
    score_directory(source, [9, 8, None])
    manifest = source / "manifest.json"
    original = json.loads(manifest.read_text())
    manifest.write_text(json.dumps(original | {"inputs_sha256": {"reference": "reference"}}))
    with pytest.raises(ValueError, match="incomplete score manifest"):
        _source(source)
    manifest.write_text(json.dumps(original))
    with (source / "maxima.tsv").open("a") as handle:
        handle.write("\n")
    with pytest.raises(ValueError, match="maxima.tsv differs"):
        _source(source)
    manifest.write_text(json.dumps(json.loads(manifest.read_text()) | {"withholding_folds": 1}))
    with pytest.raises(ValueError, match="ordinary score"):
        _source(source)


def test_neighborhood_cli_binds_the_rule_for_complete_query_calibration(tmp_path, capsys):
    from pathlib import Path
    from zipfile import ZipFile

    import numpy as np

    from vdjmatch.cli.__main__ import main as cli

    examples = Path(__file__).resolve().parents[2] / "examples" / "inputs"
    reference = tmp_path / "reference.zip"
    with ZipFile(reference, "w") as archive:
        archive.write(examples / "reference.tsv", "vdjdb.txt")
    command = ["score", str(examples / "cohort" / "sample_a.tsv"), "--vdjdb", str(reference),
               "--species", "human", "--locus", "TRB", "--threads", "1"]
    assert cli([*command, "--neighborhood", "hard", "--output-dir", str(tmp_path / "query")]) == 0
    for arm in ("hard", "early", "inverse-rank", "inverse-rank-distinct"):
        assert cli([*command, "--neighborhood", arm, "--output-dir", str(tmp_path / arm),
                    "--maxima-only", "--null-source", "synthetic"]) == 0
        assert not (tmp_path / arm / "base.npz").exists()
        maxima = pl.read_csv(tmp_path / arm / "maxima.tsv", separator="\t")
        if arm == "inverse-rank":
            assert (maxima["relative_support"] > 0).all()
            np.testing.assert_equal(maxima["relative_support"].to_numpy(), np.exp2(maxima["score"].to_numpy()))
        else:
            assert "relative_support" not in maxima.columns
    full, binding, *_ = _source(tmp_path / "query")
    compact, compact_binding, *_ = _source(tmp_path / "hard")
    assert binding == compact_binding
    assert full["score"].equals(compact["score"])
    assert full["score"].to_list() == pytest.approx([np.log2(3)] * 2)
    assert (full["target"].str.contains("DEMO_A")).all()
    assert binding["competitive_rule"]["neighborhood"] == "hard"
    from vdjmatch.db.cache import sha256
    from vdjmatch.runner import scoring, paired_input
    for module in (scoring, paired_input):
        assert binding["score_sources_sha256"][module.__name__] == sha256(Path(module.__file__))
    assert "vdjmatch.evalue.neighborhood" in binding["score_sources_sha256"]
    calibrated = ["blast", str(tmp_path / "query"), "--target-fpr", ".5", "--confidence", ".75",
                  "--output-prefix", str(tmp_path / "calibrated"), "--null-dir"]
    assert cli([*calibrated, str(tmp_path / "hard")]) == 0
    calls = pl.read_csv(tmp_path / "calibrated.calls.tsv", separator="\t")
    assert calls["E_null"].to_list() == [1., 1.]
    with pytest.raises(SystemExit) as error:
        cli([*calibrated, str(tmp_path / "early")])
    assert error.value.code == 2
    assert "query and null VDJmatch inputs must match" in capsys.readouterr().err
    stratified = tmp_path / "class-II"
    assert cli([*command, "--neighborhood", "hard", "--score-mhc-class", "MHCII",
                "--output-dir", str(stratified)]) == 0
    assert _source(stratified)[1]["score_geometry"]["mhc_class"] == "MHCII"
    hamming = tmp_path / "hamming"
    assert cli([*command, "--neighborhood", "hard", "--neighborhood-distance", "hamming",
                "--maxima-only", "--null-source", "synthetic", "--output-dir", str(hamming)]) == 0
    _, hamming_binding, *_ = _source(hamming)
    # The receipt records the whole declared rule, the inert parts included: a reader has to
    # be able to see that the junction was unshaped and the interface term off, not infer it.
    # `position_weighting` reads `uniform` although 1.5.0 defaults to `auto`, because a
    # substituted geometry carries no per-position weights and `auto` resolves there; the
    # scale is the default table's, which a named table always sets.
    assert hamming_binding["competitive_rule"]["distance"] == {
        "scoring_geometry": "hamming", "position_weighting": "uniform", "interface_weight": 0.0,
        "cost_table_scale": pytest.approx(363.25)}
    assert "vdjmatch.match.alignment" in hamming_binding["score_sources_sha256"]
    with pytest.raises(SystemExit) as error:
        cli([*calibrated, str(hamming)])
    assert error.value.code == 2
    assert "query and null VDJmatch inputs must match" in capsys.readouterr().err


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
    command = ["score", str(examples / "cohort" / "sample_a.tsv"), "--vdjdb", str(reference),
               "--species", "human", "--locus", "TRB", "--threads", "1", "--neighborhood", "early"]
    full, masked = tmp_path / "full", tmp_path / "masked"
    assert cli([*command, "--output-dir", str(full)]) == 0
    assert cli([*command, "--exclude-source-exact", "synthetic-DEMO_A0", "--output-dir", str(masked)]) == 0
    assert (full / "targets.tsv").read_bytes() == (masked / "targets.tsv").read_bytes()
    members = pl.read_csv(masked / "memberships.tsv", separator="\t")
    assert members.drop("source_exact_maskable").equals(pl.read_csv(full / "memberships.tsv", separator="\t"))
    assert members["source_exact_maskable"].to_list() == [True, False, True, True]
    with np.load(full / "base.npz") as before, np.load(masked / "base.npz") as after:
        a, b = before["base"], after["base"]
        assert b[0, 0] < a[0, 0]  # The source-only exact DEMO_A hit is absent.
        assert b[0, 1] > a[0, 1]  # The same hit is also masked in the DEMO_B control.
        np.testing.assert_array_equal(a[1], b[1])  # The shared hit has independent support.
    _, binding, *_ = _source(masked)
    assert binding["reference_keys"] == 4
    assert binding["competitive_rule"]["exact_only_source"] == "synthetic-DEMO_A0"


@pytest.mark.parametrize("keep_linked", [True, False])
def test_paired_neighborhood_marginals_use_the_full_target_axis(tmp_path, keep_linked):
    from pathlib import Path
    from zipfile import ZipFile

    import numpy as np

    from vdjmatch.cli.__main__ import main as cli

    examples = Path(__file__).resolve().parents[2] / "examples" / "inputs"
    original = pl.read_csv(examples / "reference.tsv", separator="\t")
    query = original.filter(complex_id="DEMO_A0")
    marginal = query.with_columns(epitope=pl.lit("MARGINAL"), complex_id=pl.col("gene"))
    split = query.with_columns(
        epitope=pl.lit("SPLIT"), complex_id=pl.concat_str(pl.lit("split"), pl.col("gene")),
        mhc_a=pl.when(pl.col("gene").eq("TRA")).then(pl.lit("HLA-A*03:01")).otherwise(pl.lit("HLA-A*04:01")),
    )
    reference = tmp_path / "reference.zip"
    with ZipFile(reference, "w") as archive:
        records = [original, marginal, split] if keep_linked else [marginal, split]
        archive.writestr("vdjdb.txt", pl.concat(records).write_csv(separator="\t"))
    queries = query.select(pair_id=pl.col("complex_id"), locus=pl.col("gene"), junction_aa=pl.col("cdr3"),
                           v_call=pl.col("v"), j_call=pl.col("j"))

    def score(lane, name, *options):
        path = tmp_path / f"{name}.tsv"
        cases = queries if lane == "paired" else queries.filter(locus=lane)
        cases.write_csv(path, separator="\t")
        output = tmp_path / name
        assert cli(["score", str(path), "--vdjdb", str(reference), "--species", "human",
                    "--locus", lane, "--neighborhood", "early", "--threads", "1",
                    "--output-dir", str(output), *options]) == 0
        targets = pl.read_csv(output / "targets.tsv", separator="\t")["target"].to_list()
        with np.load(output / "base.npz") as data:
            return dict(zip(targets, data["base"][0], strict=True))

    alpha, beta = score("TRA", "alpha"), score("TRB", "beta")
    linked = score("paired", "linked") if keep_linked else {}
    observed = score("paired", "mixed", "--paired-marginals")
    assert set(observed) == set(linked) | set(alpha) | set(beta)
    for target, actual in observed.items():
        l_score = linked.get(target, -np.inf)
        m_score = alpha.get(target, -np.inf) + beta.get(target, -np.inf)
        expected = (2 / 3) * l_score + m_score / 3 if np.isfinite(l_score) and np.isfinite(m_score) else max(l_score, m_score)
        assert actual == expected
        if json.loads(target)[0] == "SPLIT":
            assert actual == -np.inf
        elif json.loads(target)[0] == "MARGINAL":
            assert np.isfinite(actual) and actual == m_score
    _, binding, *_ = _source(tmp_path / "mixed")
    assert binding["competitive_rule"]["same_target_marginals"]["weight"] == 1 / 3
    masked = score("paired", "masked", "--paired-marginals", "--exclude-exact")
    marginal_label = next(target for target in masked if json.loads(target)[0] == "MARGINAL")
    assert masked[marginal_label] == -np.inf


@pytest.mark.parametrize("locus", ["TRB", "paired"])
def test_neighborhood_cost_table_changes_scores_and_binds_calibration(tmp_path, capsys, locus):
    from itertools import combinations
    from pathlib import Path
    from zipfile import ZipFile

    import numpy as np

    from vdjmatch.cli.__main__ import main as cli
    from vdjmatch.db.cache import sha256

    examples = Path(__file__).resolve().parents[2] / "examples" / "inputs"
    reference = tmp_path / "reference.zip"
    with ZipFile(reference, "w") as archive:
        archive.write(examples / "reference.tsv", "vdjdb.txt")
    query = examples / "cohort/sample_a.tsv"
    if locus == "paired":
        query = tmp_path / "paired.tsv"
        pl.read_csv(examples / "reference.tsv", separator="\t").filter(complex_id="DEMO_A0").select(
            pair_id=pl.col("complex_id"), locus=pl.col("gene"), junction_aa=pl.col("cdr3"),
            v_call=pl.col("v"), j_call=pl.col("j"),
        ).write_csv(query, separator="\t")
    # What is under test is that the cost-table path is scale-invariant, not which table
    # the package ships. The scaled file below is 84 times the deployed costs, so the run
    # it must reproduce names the deployed table; the cost-table runs name no matrix,
    # because a file and a matrix may not both set the table.
    #
    # The weighting is pinned to `uniform` rather than taken from the 1.5.0 default,
    # because the two paths do NOT agree under `ndn`: the per-position weights and the
    # table scale interact, so 84x the costs is not 84x the weighted distance. That is a
    # defect in the `--neighborhood-cost-table` diagnostic path, filed separately; it does
    # not touch the named-matrix path every benchmark lane and the new default run on.
    command = ["score", str(query), "--vdjdb", str(reference),
               "--species", "human", "--locus", locus, "--threads", "1", "--exclude-exact",
               "--neighborhood", "inverse-rank", "--score-position-weighting", "uniform"]
    if locus == "paired":
        command.append("--paired-marginals")
    pairs = list(combinations("ACDEFGHIKLMNPQRSTVWY", 2))
    from vdjmatch.match.geometry import _substitution_costs, amino_acids
    symbols = amino_acids()
    deployed = _substitution_costs()
    scaled = tmp_path / "scaled.tsv"
    uniform = tmp_path / "uniform.tsv"
    header = "aa.1\taa.2\tcost\n"
    unscaled = tmp_path / "unscaled.tsv"
    unscaled.write_text(header + "".join(
        f"{a}\t{b}\t{int(deployed[symbols.index(a), symbols.index(b)])}\n" for a, b in pairs
    ))
    scaled.write_text(header + "".join(
        f"{a}\t{b}\t{84 * int(deployed[symbols.index(a), symbols.index(b)])}\n" for a, b in pairs
    ))
    uniform.write_text(header + "".join(f"{a}\t{b}\t336\n" for a, b in pairs))
    native, matrix, null = (tmp_path / name for name in ("native", "matrix", "null"))
    # Scale invariance is compared between two cost-table runs rather than against a named
    # table: a cost file carries only the twenty real residues, and the loader rebuilds the
    # B/Z/X/* rows that the V-loop templates use, so a file cannot reproduce a named table
    # whose own padding differs. Both runs here take the same rebuilt padding.
    assert cli([*command, "--neighborhood-cost-table", str(unscaled), "--output-dir", str(native)]) == 0
    assert cli([*command, "--neighborhood-cost-table", str(scaled), "--output-dir", str(matrix)]) == 0
    assert cli([*command, "--neighborhood-cost-table", str(uniform), "--output-dir", str(null),
                "--maxima-only", "--null-source", "synthetic"]) == 0
    np.testing.assert_array_equal(np.load(native / "base.npz")["base"], np.load(matrix / "base.npz")["base"])
    before, binding, *_ = _source(matrix)
    after, null_binding, *_ = _source(null)
    assert not before["score"].equals(after["score"])
    assert binding["competitive_rule"]["cost_table"]["sha256"] == sha256(scaled)
    assert null_binding["competitive_rule"]["cost_table"]["sha256"] == sha256(uniform)
    balanced = tmp_path / "balanced"
    assert cli([*command, "--neighborhood-cost-table", str(scaled), "--reference-balanced",
                "--output-dir", str(balanced)]) == 0
    _, balanced_binding, *_ = _source(balanced)
    rule = balanced_binding["competitive_rule"]["reference_balanced"]
    assert rule["key_weights"] == ("unit" if locus == "paired" else "equal-source-mass-within-pool")
    assert rule["quarter_median_component"] == ("weaker-marginal" if locus == "paired" else "combined")
    assert balanced_binding != binding
    balanced_maxima = tmp_path / "balanced-maxima"
    assert cli([*command, "--neighborhood-cost-table", str(scaled), "--reference-balanced",
                "--threads", "3", "--maxima-only", "--output-dir", str(balanced_maxima)]) == 0
    before, _, *_ = _source(balanced)
    after, maxima_binding, *_ = _source(balanced_maxima)
    assert before.equals(after) and maxima_binding == balanced_binding
    with pytest.raises(SystemExit) as error:
        cli(["blast", str(matrix), "--null-dir", str(null), "--target-fpr", ".5",
             "--confidence", ".75", "--output-prefix", str(tmp_path / "calibrated")])
    assert error.value.code == 2
    assert "query and null VDJmatch inputs must match" in capsys.readouterr().err
    excessive = tmp_path / "excessive.tsv"
    excessive.write_text(header + "".join(f"{a}\t{b}\t70000000\n" for a, b in pairs))
    with pytest.raises(SystemExit) as error:
        cli([*command, "--neighborhood-cost-table", str(excessive),
             "--output-dir", str(tmp_path / "excessive")])
    assert error.value.code == 2
    assert "native integer" in capsys.readouterr().err


@pytest.mark.parametrize("locus, mask_source, neighborhood", [
    ("TRB", False, True), ("TRB", True, True), ("paired", False, True), ("TRB", False, False),
])
def test_scoped_score_keeps_unsearched_same_peptide_memberships(tmp_path, locus, mask_source, neighborhood):
    from pathlib import Path
    from zipfile import ZipFile

    import numpy as np

    from vdjmatch.aggregate.candidates import PMHC
    from vdjmatch.cli.__main__ import main as cli

    records = pl.read_csv(Path(__file__).resolve().parents[2] / "examples/inputs/reference.tsv", separator="\t")
    shared = records.filter(complex_id="DEMO_B0").with_columns(
        epitope=pl.lit("DEMO_A"), mhc_a=pl.lit("HLA-A*03:01"),
        complex_id=pl.lit("shared"), reference_id=pl.lit("alternate-restriction"),
    )
    ref = tmp_path / "reference.zip"
    with ZipFile(ref, "w") as archive:
        archive.writestr("vdjdb.txt", pl.concat([records, shared]).write_csv(separator="\t"))
    queries = records.filter(pl.col("complex_id").is_in(["DEMO_A0", "DEMO_B0"]))
    if locus != "paired":
        queries = queries.filter(gene=locus)
    query_path = tmp_path / "query.tsv"
    queries.select(pair_id=pl.col("complex_id"), locus=pl.col("gene"), junction_aa=pl.col("cdr3"),
                   v_call=pl.col("v"), j_call=pl.col("j")).write_csv(query_path, separator="\t")
    selected = records.filter(complex_id="DEMO_A0").select(PMHC).unique()
    p = tmp_path / "search.tsv"
    selected.write_csv(p, separator="\t")
    cmd = ["score", str(query_path), "--vdjdb", str(ref), "--species", "human", "--locus", locus,
           "--threads", "1"]
    if neighborhood:
        cmd += ["--neighborhood", "inverse-rank"]
    if locus == "paired":
        cmd.append("--paired-marginals")
    if mask_source:
        cmd += ["--exclude-source-exact", "synthetic-DEMO_A0"]
    full, scoped = (tmp_path / name for name in ("full", "scoped"))
    assert cli([*cmd, "--output-dir", str(full)]) == 0
    assert cli([*cmd, "--search-targets", str(p), "--output-dir", str(scoped)]) == 0
    axis = pl.read_csv(full / "targets.tsv", separator="\t").with_row_index("column")
    index, label = next((index, label) for index, label in axis.select("column", "target").iter_rows()
                        if tuple(json.loads(label)) == selected.row(0))
    with np.load(full / "base.npz") as a, np.load(scoped / "base.npz") as b:
        np.testing.assert_array_equal(a["base"][:, [index]], b["base"])
    all_members = pl.read_csv(full / "memberships.tsv", separator="\t").filter(target=label)
    assert pl.read_csv(scoped / "memberships.tsv", separator="\t").equals(all_members)
    maxima = pl.read_csv(scoped / "maxima.tsv", separator="\t")
    assert maxima["target"].to_list() == [label, label] and not maxima["tied"].any()
    _, scoped_binding, *_ = _source(scoped)
    _, full_binding, *_ = _source(full)
    assert scoped_binding["target_axis_sha256"] != full_binding["target_axis_sha256"]
    assert "target_scope" not in full_binding["competitive_rule"]


    pl.concat([selected, selected]).write_csv(p, separator="\t")
    with pytest.raises(SystemExit) as error:
        cli([*cmd, "--search-targets", str(p), "--output-dir", str(tmp_path / "duplicate")])
    assert error.value.code == 2


def test_inverse_rank_support_preserves_abstention(tmp_path):
    from pathlib import Path
    from zipfile import ZipFile

    import numpy as np
    from vdjmatch.cli.__main__ import main as cli

    examples = Path(__file__).resolve().parents[2] / "examples" / "inputs"
    source = (examples / "reference.tsv").read_text().splitlines()
    # Two distinct pMHC labels have precisely the same reference population.
    entries = [row for row in source[1:] if "DEMO_A" in row]
    duplicate = [row.replace("DEMO_A", "DEMO_B") for row in entries]
    reference = tmp_path / "reference.zip"
    with ZipFile(reference, "w") as archive:
        archive.writestr("vdjdb.txt", "\n".join([source[0], *entries, *duplicate]) + "\n")
    output = tmp_path / "scores"
    assert cli(["score", str(examples / "cohort" / "sample_a.tsv"), "--vdjdb", str(reference),
                "--species", "human", "--locus", "TRB", "--threads", "1",
                "--neighborhood", "inverse-rank", "--output-dir", str(output)]) == 0
    maxima = pl.read_csv(output / "maxima.tsv", separator="\t")
    assert maxima["tied"].all() and maxima["maximum"].is_finite().all()
    assert maxima["relative_support"].null_count() == maxima["score"].null_count() == maxima.height
    with np.load(output / "base.npz") as matrix:
        assert matrix.files == ["base"]
        np.testing.assert_equal(matrix["base"][:, 0], matrix["base"][:, 1])


def test_public_blast_requires_the_same_native_scoring_geometry(tmp_path, capsys):
    from pathlib import Path
    from vdjmatch.cli.__main__ import main as cli

    examples = Path(__file__).resolve().parents[2] / "examples" / "inputs"
    score = ["score", str(examples / "database_queries.tsv"), "--reference", str(examples / "reference.tsv"),
             "--reference-format", "labels", "--species", "human", "--locus", "TRB", "--threads", "1",
             "--neighborhood", "inverse-rank", "--maxima-only", "--null-source", "synthetic",
             "--score-position-weighting", "uniform"]
    # There is one substitution table, so the two rules differ in their region set instead:
    # the contract is that a query and a null scored by different rules cannot calibrate,
    # whichever rule component differs.
    for regions in ("cdr12plus", "cdr12-fmu"):
        assert cli([*score, "--score-regions", regions, "--output-dir", str(tmp_path / regions)]) == 0
    blast = ["blast", str(tmp_path / "cdr12plus"), "--target-fpr", ".5", "--confidence", ".9",
             "--output-prefix", str(tmp_path / "calls"), "--null-dir"]
    with pytest.raises(SystemExit):
        cli([*blast, str(tmp_path / "cdr12-fmu")])
    assert "must match in locus, reference, model, scorer" in capsys.readouterr().err
    assert cli([*blast, str(tmp_path / "cdr12plus")]) == 0
    calls = pl.read_csv(tmp_path / "calls.calls.tsv", separator="\t")
    assert calls["null_tail_count"].to_list() == [1, 2, 3]

    # Two legacy exports can both omit the identity. Equality of missing fields
    # cannot establish that the same geometry produced their scores.
    path = tmp_path / "cdr12plus" / "manifest.json"
    manifest = json.loads(path.read_text())
    del manifest["score_geometry"]
    path.write_text(json.dumps(manifest))
    with pytest.raises(ValueError, match="regenerate"):
        _source(path.parent)
