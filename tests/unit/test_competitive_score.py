"""Protect the frozen midpoint arithmetic and target/background boundary cases."""

import numpy as np
import pytest

from vdjmatch.evalue.competitive import (
    anchored_motif_scores, assay_local_score, paired_assay_local_score,
    paired_motif_ranking_scores,
)


def test_assay_local_score_keeps_equal_distances_and_masked_hits():
    ordered = [[2, 2, 8], [1, 4, 4], [1, np.inf, np.inf]]
    np.testing.assert_array_equal(assay_local_score(ordered, 2, 1), [-2, -2, -np.inf])


def test_paired_assay_local_score_preserves_membership_and_input():
    distances = np.array([[0, 1, 3], [1, 0, 2], [3, 2, 0]])
    exact_hits = distances == 1
    np.testing.assert_array_equal(paired_assay_local_score(distances), [-1, -1, -2])
    np.testing.assert_array_equal(paired_assay_local_score(distances, exact_hits=exact_hits), [-3, -2, -2])
    np.testing.assert_array_equal(distances.diagonal(), [0, 0, 0])
    assert paired_assay_local_score([[0]]).item() == -np.inf
    for invalid in (np.nan, -np.inf, -1, 1j):
        with pytest.raises(ValueError, match="real and nonnegative"):
            paired_assay_local_score([[0, invalid], [invalid, 0]])


def test_anchored_motif_scores_counts_distinct_reference_observations():
    refs = [("a", "CASAAAFF"), ("a", "CASAAAFF"), ("b", "CASRRRFF")]
    result = anchored_motif_scores(refs, ["CASAAAFF", "CAS"], ["a", "b", "empty"])
    prior = 3 / 5
    np.testing.assert_allclose(result[0, :2], np.log([(2 + 2 * prior) / (4 * prior), 2 / 3]))
    assert np.isneginf(result[1]).all()
    assert np.isneginf(result[:, 2]).all()


def test_anchored_motif_scores_borrow_from_compatible_siblings():
    refs = [("a", "CASAAAFF"), ("b", "CASRRRFF")]
    result = anchored_motif_scores(
        refs, ["CASAAAFF"], ["a", "b"],
        reference_pool=["CASAAAFF", "CASRRRFF"],
        sibling_references={"a": ["CASAAAFA"]},
    )
    prior = (2 / 3) * (1 / 2) + (1 / 3) * (2 / 3)
    np.testing.assert_allclose(result[0], np.log([(1 + 2 * prior) / (3 * prior), 2 / 3]))


def test_anchored_tetramer_uses_longer_windows():
    refs = [("a", "CASAAAAFF"), ("b", "CASRRRRFF")]
    result = anchored_motif_scores(refs, ["CASAAAAFF", "CASAAAFF"], ["a", "b"], motif_length=4)
    np.testing.assert_allclose(result[0], np.log([4 / 3, 2 / 3]))
    assert np.isneginf(result[1]).all()


def test_frozen_paired_maxima_exports_only_unique_winners_as_callable_scores():
    from vdjmatch.cli.score import _maxima_table

    scores = np.array([[0, -1], [2, 2], [-np.inf, -np.inf]])
    # `target` still names a unique winner and nothing else, so every caller that reads a
    # single call keeps reading one. `targets` is the end user's column: a tie names both
    # equally supported targets rather than answering "ambiguous" and naming nothing.
    expected = [("01", "A", "A", 0., 0., False), ("02", None, "A;B", 2., None, True),
                ("03", None, None, None, None, False)]
    table = _maxima_table(["01", "02", "03"], scores, ["A", "B"], None)
    assert table.rows() == expected
    nulls = _maxima_table(["01", "02", "03"], scores, ["A", "B"], "generated")
    assert nulls.rows() == [(*row, "null", "generated") for row in expected]


def test_one_pmhc_written_at_two_field_resolutions_is_one_answer_not_a_tie():
    import json

    from vdjmatch.cli.score import _maxima_table

    broad = json.dumps(["TPRVTGGGAM", "HLA-B*07", "B2M", "MHCI"], separators=(",", ":"))
    exact = json.dumps(["TPRVTGGGAM", "HLA-B*07:02", "B2M", "MHCI"], separators=(",", ":"))
    other = json.dumps(["LPRRSGAAGA", "HLA-B*07:02", "B2M", "MHCI"], separators=(",", ":"))
    # The same peptide under a broad and a refined HLA field: the reference pool is the
    # same hypothesis twice, so the score MUST agree, and the refined spelling is the
    # answer. A tie between two genuinely different peptides stands and names both.
    refined, genuine = _maxima_table(
        ["refined", "genuine"], np.array([[3., 3., 1.], [1., 1., 1.]]),
        [broad, exact, other], None).rows()
    assert refined[1] == exact and refined[5] is False
    assert genuine[1] is None and genuine[5] is True
    assert genuine[2] == ";".join([broad, exact, other])


def test_paired_motif_refinement_leaves_top_ties_and_unsupported_cells():
    frozen = [[-1, -1, -2, -np.inf], [-1, -2, -3, -4]]
    tra = [[4, -4, 5, 3], [0, -2, 4, 7]]
    trb = [[7, 7, 3, 0], [0, -1, 3, 6]]
    actual = paired_motif_ranking_scores(frozen, tra, trb, [9, 8, 7, 2],
                                         support_weight=1, conflict_weight=1/8)
    cap = np.nextafter(-1., -np.inf)
    np.testing.assert_array_equal(actual, [[-1, -1, cap, -np.inf], [-1, -2.25, cap, -4]])
    alternative = [[0, 0, -10, 4], [4, -np.inf, -6, -2]]
    refined = paired_motif_ranking_scores(frozen, tra, trb, [9, 8, 7, 2],
                                          support_weight=1, conflict_weight=1/8,
                                          lower_tier_base=alternative)
    np.testing.assert_array_equal(refined, [[-1, -1, -7, -np.inf], [-1, -2.25, -3, -2]])
    with pytest.raises(ValueError, match="finite score range"):
        paired_motif_ranking_scores([[0, -1]], [[0, -2]], [[0, -2]], [3, 3],
                                    support_weight=0, conflict_weight=1e308)
