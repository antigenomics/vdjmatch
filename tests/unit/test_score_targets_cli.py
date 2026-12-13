import numpy as np
import polars as pl
import pytest

from vdjmatch.cli.__main__ import main


def test_score_targets_preserves_binary64_arithmetic_for_lower_precision_inputs(tmp_path):
    source = np.float32(1.13)
    rectangle = tmp_path / "source.npz"
    np.savez(rectangle, query_id=["q"], reference_key=["r"],
             native=np.array([[7]], dtype=np.float32), query_junction=[["CASSYF"]],
             reference_junction=[["CASSLF"]], query_v=[["TRBV19*01"]], reference_v=[["TRBV19*01"]],
             background=np.array([np.inf], dtype=np.float32), source_log2=np.array([source]))
    prefix = tmp_path / "scores"
    assert main(["score-targets", str(rectangle), "--locus", "TRB", "--output-prefix", str(prefix)]) == 0
    actual = pl.read_csv(prefix.with_suffix(".scores.tsv"), separator="\t")
    assert actual["native_score"].item() == -7.0
    # The score is the nearest eligible distance, negated. The per-lane source bonus that
    # used to add `9/32` bits of independent-reference support went with the competitive
    # route's twelve fitted constants.
    assert actual["score"].item() == -7.0


def test_score_targets_excludes_exact_junction_hits_only(tmp_path):
    rectangle = tmp_path / "rectangle.npz"
    np.savez(rectangle, query_id=["q", "no-support"], reference_key=["r1", "r2"],
             native=[[0, 12], [np.inf, np.inf]],
             query_junction=[["CASSYF"], ["CASLYF"]], reference_junction=[["CASSYF"], ["CASSLF"]],
             query_v=[["TRBV19*01"], ["TRBV19*01"]], reference_v=[["TRBV19*01"], ["TRBV19*01"]],
             background=[np.inf, np.inf], source_log2=[0, 0])
    prefix = tmp_path / "result"
    assert main(["score-targets", str(rectangle), "--locus", "TRB", "--exclude-exact",
                 "--output-prefix", str(prefix)]) == 0
    rows = pl.read_csv(prefix.with_suffix(".scores.tsv"), separator="\t")
    assert rows.rows() == [("q", -12.0, -12.0), ("no-support", None, None)]


# Without exclusion the nearest hit is the exact paired key at distance 0, so the score is
# -0.0; the frozen rule's second-hit gap weight used to pull it to -0.6.
@pytest.mark.parametrize("exclude_exact,expected", [(False, -0.0), (True, -12.0)])
def test_score_targets_requires_both_paired_junctions_for_exclusion(
    tmp_path, exclude_exact, expected,
):
    rectangle = tmp_path / "paired.npz"
    np.savez(
        rectangle, query_id=["q"], reference_key=["paired", "alpha-only"],
        native=[[0, 12]], query_junction=[["CAVGF", "CASSYF"]],
        reference_junction=[["CAVGF", "CASSYF"], ["CAVGF", "CASSLF"]],
        query_v=[["TRAV1-1*01", "TRBV19*01"]],
        reference_v=[["TRAV1-1*01", "TRBV19*01"]] * 2,
        background=[np.inf], source_log2=[0, 0],
    )
    prefix = tmp_path / "result"
    args = ["score-targets", str(rectangle), "--locus", "paired", "--output-prefix", str(prefix)]
    if exclude_exact:
        args.append("--exclude-exact")
    assert main(args) == 0
    rows = pl.read_csv(prefix.with_suffix(".scores.tsv"), separator="\t")
    assert rows["score"].to_list() == pytest.approx([expected])


def test_score_targets_rejects_mismatched_axes_before_export(tmp_path):
    rectangle = tmp_path / "malformed.npz"
    np.savez(rectangle, query_id=["q"], reference_key=["r1", "r2"],
             native=[[0.]], query_junction=[["CASSYF"]], reference_junction=[["CASSYF"]],
             query_v=[["TRBV19*01"]], reference_v=[["TRBV19*01"]],
             background=[np.inf], source_log2=[0])
    prefix = tmp_path / "result"
    with pytest.raises((ValueError, SystemExit)):
        main(["score-targets", str(rectangle), "--locus", "TRB", "--output-prefix", str(prefix)])
    assert not prefix.with_suffix(".scores.tsv").exists()
    assert not prefix.with_suffix(".manifest.json").exists()


def test_mock_panel_shortlist_preserves_inclusive_cutoff_and_empty_panel():
    from vdjmatch.aggregate.panels import _PanelScorer
    from vdjmatch.match.score_rule import _regional_corrections
    from vdjmatch.match.geometry import precompute_v_loop_distances

    context = precompute_v_loop_distances(species="human")
    geometry = _regional_corrections(context, "TRB")
    allele = geometry[0][0]
    panels = _PanelScorer(
        ["CASSTLGYF", "CASWF"], [allele] * 2,
        [np.array([0]), np.array([1]), np.array([], dtype=int)],
        context, geometry, 0, 1,
    )
    calls = np.zeros((3, 3), dtype=bool)
    for indices, passed in panels.batches(["CASSTLGYF", "CASWF", "CASLYF"], [allele] * 3):
        calls[indices] = passed
    np.testing.assert_array_equal(calls, [
        [True, False, False], [False, True, False], [False, False, False],
    ])


def _arm_rectangle(path):
    """Two TRB queries against three reference keys, all resolvable by the model."""
    np.savez(path, query_id=["q1", "q2"], reference_key=["r1", "r2", "r3"],
             native=[[9.0, 21.0, 30.0], [24.0, 6.0, 33.0]],
             query_junction=[["CASSIRSSYEQYF"], ["CASSPGQGAYEQYF"]],
             reference_junction=[["CASSIRWSYEQYF"], ["CASSLGQGAHEQYF"], ["CASSQDTGELFF"]],
             query_v=[["TRBV19*01"], ["TRBV7-9*01"]],
             reference_v=[["TRBV19*01"], ["TRBV7-9*01"], ["TRBV5-1*01"]],
             background=[40.0, 40.0], source_log2=[0, 0, 0])


def _scores(tmp_path, name, *extra):
    rectangle = tmp_path / "arm.npz"
    if not rectangle.exists():
        _arm_rectangle(rectangle)
    prefix = tmp_path / name
    assert main(["score-targets", str(rectangle), "--locus", "TRB",
                 "--output-prefix", str(prefix), *extra]) == 0
    rows = pl.read_csv(prefix.with_suffix(".scores.tsv"), separator="\t")
    import json
    return rows, json.loads(prefix.with_suffix(".manifest.json").read_text())


def test_the_target_matrix_arm_replaces_the_target_side_and_leaves_the_comparator_alone(tmp_path):
    """The point of the arm: our geometry scores the targets, theirs still says what a hit is."""
    base, base_manifest = _scores(tmp_path, "base")
    arm, arm_manifest = _scores(tmp_path, "arm", "--target-matrix", "vdjam")
    # The comparator's own score is read off the supplied rectangle either way.
    assert arm["native_score"].to_list() == base["native_score"].to_list()
    # The candidate score is not, because the target distance is now ours.
    assert arm["score"].to_list() != base["score"].to_list()
    assert base_manifest["target_matrix"] is None and base_manifest["recomputed_coordinates"] == 0
    assert arm_manifest["target_matrix"] == "vdjam"
    # Every coordinate here resolves, so the comparator fallback is not used.
    assert arm_manifest["recomputed_coordinates"] == arm_manifest["target_coordinates"] == 6


def test_an_unresolvable_coordinate_keeps_the_supplied_distance(tmp_path):
    """A fallback that silently scored zero would look like a very good hit."""
    rectangle = tmp_path / "fallback.npz"
    np.savez(rectangle, query_id=["q"], reference_key=["r"],
             native=[[9.0]], query_junction=[["CASSIRSSYEQYF"]],
             reference_junction=[["CASSIRWSYEQYF"]],
             query_v=[["TRBV19*01"]], reference_v=[["not-a-gene"]],
             background=[40.0], source_log2=[0])
    prefix = tmp_path / "result"
    assert main(["score-targets", str(rectangle), "--locus", "TRB", "--target-matrix", "vdjam", "--output-prefix", str(prefix)]) == 0
    import json
    manifest = json.loads(prefix.with_suffix(".manifest.json").read_text())
    assert manifest["recomputed_coordinates"] == 0 and manifest["target_coordinates"] == 1
    rows = pl.read_csv(prefix.with_suffix(".scores.tsv"), separator="\t")
    plain = pl.read_csv(
        (lambda p: (main(["score-targets", str(rectangle), "--locus", "TRB",
                          "--output-prefix", str(p)]), p)[1])(tmp_path / "plain")
        .with_suffix(".scores.tsv"), separator="\t")
    assert rows["score"].to_list() == plain["score"].to_list()


def test_contact_weights_enter_the_recomputed_target_once(tmp_path):
    from vdjmatch.match.geometry import distance_matrix, precompute_v_loop_distances
    from vdjmatch.match.score_rule import deployed_scale

    q, r = "TRBV19*01", "TRBV7-9*01"
    junction = "CASSIRSSYEQYF"
    # Seven scoring arrays suffice; earlier files also carry two unused support arrays.
    path = tmp_path / "arm.npz"
    np.savez(path, query_id=["q"], reference_key=["r"], native=[[9.]],
             query_junction=[[junction]], reference_junction=[[junction]],
             query_v=[[q]], reference_v=[[r]])
    rows, _ = _scores(tmp_path, "weighted", "--contact-partner", "mhc", "--target-matrix",
                      "vdjam", "--target-v-regions", "cdr12-fmu")
    context = precompute_v_loop_distances(contact_partner="mhc", v_regions="cdr12-fmu")
    expected = distance_matrix([junction], [junction], [q], [r], v_loop_distances=context)
    assert rows["native_score"].item() == -9.
    assert rows["score"].item() == -expected.item() * deployed_scale(context)


def test_observed_and_mock_panels_count_the_same_receptor_at_the_same_distance():
    from vdjmatch.aggregate.panels import VxMockPanels

    panels = pl.DataFrame({"group_id": [0, 0], "replicate": [-1, 0],
                           "junction_aa": ["CASSIRSSYEQYF"] * 2, "v": ["TRBV19*01"] * 2})
    observations = panels.head(1).select("junction_aa", "v").with_columns(pl.lit(7).alias("count"))
    counts = VxMockPanels(0).count(observations, panels, threads=1)
    assert counts["matched_records"].to_list() == [1, 1]
    assert counts["matched_reads"].to_list() == [7, 7]


def test_fixed_target_adjustment_skips_cdr25_when_excluded(monkeypatch):
    from vdjmatch.match.score_rule import REGION_WEIGHTS, _regional_corrections
    from vdjmatch.match.geometry import precompute_v_loop_distances

    full = precompute_v_loop_distances(v_regions="cdr12plus")
    reduced = precompute_v_loop_distances(v_regions="cdr12-fmu")
    full_cost = _regional_corrections(full, "TRB")[1]
    reduced_cost = _regional_corrections(reduced, "TRB")[1]
    monkeypatch.setitem(REGION_WEIGHTS, "cdr25", 0.0)
    assert np.any(_regional_corrections(full, "TRB")[1] != full_cost)
    np.testing.assert_array_equal(_regional_corrections(reduced, "TRB")[1], reduced_cost)
