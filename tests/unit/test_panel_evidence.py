"""Check fixed panel composition, positional encoding and Jeffreys-smoothed evidence in bits."""
from __future__ import annotations

import numpy as np
import pytest

from vdjmatch.evalue.panel_evidence import ALPHA, junction_cells, panel_evidence

AA = "ACDEFGHIKLMNPQRSTVWY"


def _junctions(count, middle, seed=5):
    rng = np.random.default_rng(seed)
    return ["CAS" + "".join(rng.choice(list(middle), 9)) + "YF" for _ in range(count)]


def test_positions_are_indexed_from_both_ends_of_the_trimmed_junction():
    rows, slots, residues = junction_cells(["CASQWERTYIPAYF"], span=8)
    core = "QWERTYIPA"                       # CAS / YF trimmed off
    assert len(rows) == len(core) and set(rows) == {0}
    # four from the N-terminal flank, five out from the C-terminal one
    assert list(slots) == [0, 1, 2, 3, 8 + 4, 8 + 3, 8 + 2, 8 + 1, 8 + 0]
    assert [AA[r] for r in residues] == list(core)


def test_span_caps_what_a_long_junction_may_index():
    long_junction = "CAS" + "W" * 40 + "YF"
    _, slots, _ = junction_cells([long_junction], span=4)
    assert set(slots) == {0, 1, 2, 3, 4, 5, 6, 7}


def test_a_target_whose_references_carry_the_query_motif_wins_the_bits():
    # Two targets of equal size; only the first is built from the query's own alphabet.
    query = _junctions(1, "WY", seed=1)
    own = _junctions(60, "WY", seed=2)
    other = _junctions(60, "DE", seed=3)
    groups = [np.arange(0, 60), np.arange(60, 120)]
    bits = panel_evidence(query, own + other, groups)
    assert bits[0, 0] > 0 > bits[0, 1]


def test_exact_hits_and_repeated_declarations_stay_in_the_fixed_profiles():
    references = ["CASWYF", "CASDYF", "CASWYF"]
    groups = [[0, 0, 1], [1, 2]]
    # The same reference may occur twice under one target and also under another.
    bits = panel_evidence(["CASWYF", "CASDYF"], references, groups)
    expected = np.log2((2 + ALPHA) / (3 + 20 * ALPHA) / ((1 + ALPHA) / (2 + 20 * ALPHA)))
    assert bits[0] == pytest.approx([expected, -expected])
    # Changing trimmed-away residues preserves the features but removes the exact junction hit.
    assert bits[0] == pytest.approx(panel_evidence(["CARWYF"], references, groups)[0])


def test_a_query_absent_from_the_panel_keeps_the_whole_reference():
    references = _junctions(40, "WY", seed=11)
    groups = [np.arange(0, 20), np.arange(20, 40)]
    stranger = _junctions(1, "WY", seed=99)
    assert np.isfinite(panel_evidence(stranger, references, groups)).all()


def test_an_empty_panel_or_an_unindexable_query_yields_no_evidence():
    assert panel_evidence(["CASYF"], _junctions(10, AA), [np.arange(10)]).shape == (1, 1)
    assert not panel_evidence(["CASYF"], [], []).size
    # a junction shorter than the trim indexes nothing, so it earns nothing
    assert panel_evidence(["CAS"], _junctions(10, AA), [np.arange(10)]) == pytest.approx(0.0)


def test_v_profile_uses_only_the_reference_vocabulary_for_every_query():
    references = ["CAS", "CAS", "CAS"]
    groups = [[0, 1], [2]]
    query = ["CAS", "CAR", "CAT"]
    scores = panel_evidence(query, references, groups, query_values=["V1", "V1", "V3"],
                            reference_values=["V1", "V1", "V2"])
    expected = np.log2((2 + ALPHA) / (2 + 2 * ALPHA) / (ALPHA / (1 + 2 * ALPHA)))
    assert scores[:2] == pytest.approx(np.array([[expected, -expected]] * 2))
    assert np.all(scores[2] == 0)
    alone = panel_evidence(query[:1], references, groups, query_values=["V1"],
                           reference_values=["V1", "V1", "V2"])
    np.testing.assert_array_equal(alone[0], scores[0])


def test_evidence_is_a_jeffreys_smoothed_log_odds_in_bits():
    # One position, one reference each side, so the whole statistic is one ratio.
    references = ["CASWYF", "CASDYF"]
    groups = [np.array([0]), np.array([1])]
    bits = panel_evidence(["CASWYF"], references, groups)
    expected = np.log2((1 + ALPHA) / ALPHA)
    assert bits[0] == pytest.approx([expected, -expected])
