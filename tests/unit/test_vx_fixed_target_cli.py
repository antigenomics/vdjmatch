import numpy as np
import polars as pl
import pytest

from vdjmatch.cli.__main__ import main


def test_vx_fixed_target_excludes_exact_junction_hits_only(tmp_path):
    rectangle = tmp_path / "rectangle.npz"
    np.savez(rectangle, query_id=["q", "no-support"], reference_key=["r1", "r2"],
             native=[[0, 12], [np.inf, np.inf]],
             query_junction=[["CASSYF"], ["CASLYF"]], reference_junction=[["CASSYF"], ["CASSLF"]],
             query_v=[["TRBV19*01"], ["TRBV19*01"]], reference_v=[["TRBV19*01"], ["TRBV19*01"]],
             background=[np.inf, np.inf], source_log2=[0, 0])
    prefix = tmp_path / "result"
    assert main(["vx-fixed-target", str(rectangle), "--locus", "TRB", "--exclude-exact",
                 "--output-prefix", str(prefix)]) == 0
    rows = pl.read_csv(prefix.with_suffix(".scores.tsv"), separator="\t")
    assert rows.rows() == [("q", -12.0, -12.0), ("no-support", None, None)]


@pytest.mark.parametrize("exclude_exact,expected", [(False, -0.6), (True, -12.0)])
def test_vx_fixed_target_requires_both_paired_junctions_for_exclusion(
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
    args = ["vx-fixed-target", str(rectangle), "--locus", "paired", "--output-prefix", str(prefix)]
    if exclude_exact:
        args.append("--exclude-exact")
    assert main(args) == 0
    rows = pl.read_csv(prefix.with_suffix(".scores.tsv"), separator="\t")
    assert rows["score"].to_list() == pytest.approx([expected])


def test_vx_fixed_target_rejects_mismatched_axes_before_export(tmp_path):
    rectangle = tmp_path / "malformed.npz"
    np.savez(rectangle, query_id=["q"], reference_key=["r1", "r2"],
             native=[[0.]], query_junction=[["CASSYF"]], reference_junction=[["CASSYF"]],
             query_v=[["TRBV19*01"]], reference_v=[["TRBV19*01"]],
             background=[np.inf], source_log2=[0])
    prefix = tmp_path / "result"
    with pytest.raises((ValueError, SystemExit)):
        main(["vx-fixed-target", str(rectangle), "--locus", "TRB", "--output-prefix", str(prefix)])
    assert not prefix.with_suffix(".scores.tsv").exists()
    assert not prefix.with_suffix(".manifest.json").exists()


@pytest.mark.parametrize("rank", [1, 8])
def test_competitor_shortlist_is_exact_with_ties_masking_and_fallback(rank):
    from vdjmatch.cli.paired_vx_base import _competitor, _native_shortlist, _shortlisted_competitor

    axis = np.arange(128, dtype=float) // 2
    native = np.array([axis, axis[::-1], np.full(128, np.inf), np.zeros(128)])
    native[0, :3] = np.inf
    rows = np.arange(len(native))
    shortlist = _native_shortlist(native)
    for background in (np.arange(0, 20), np.arange(80, 128), np.array([95, 96]), np.array([], dtype=int)):
        expected = _competitor(native[:, background], rank)
        np.testing.assert_array_equal(
            _shortlisted_competitor(native, rows, background, rank, shortlist), expected,
        )


def test_mock_panel_shortlist_preserves_inclusive_cutoff_and_empty_panel():
    from vdjmatch.aggregate.vx_panels import _PanelScorer
    from vdjmatch.cli.paired_vx_base import _regional_corrections
    from vdjmatch.match.geometry import precompute_v_loop_distances

    context = precompute_v_loop_distances(species="human")
    geometry = _regional_corrections(context, "TRB")
    allele = geometry[0][0]
    panels = _PanelScorer(
        ["CASSTLGYF", "CASWF"], [allele] * 2,
        [np.array([0]), np.array([1]), np.array([], dtype=int)],
        [np.zeros(1), np.zeros(1), np.zeros(0)],
        (["CASRRQGYF"], [allele]), context, geometry, 0, 1,
    )
    calls = np.zeros((3, 3), dtype=bool)
    for indices, passed in panels.batches(["CASSTLGYF", "CASWF", "CASLYF"], [allele] * 3):
        calls[indices] = passed
    np.testing.assert_array_equal(calls, [
        [True, False, False], [False, True, False], [False, False, False],
    ])
