"""One-versus-many panel evidence: the statistic, and the withdrawal it rests on.

A declared panel asks which of these targets, so the evidence for a target is its
reference population's composition against the rest of the panel's. These tests pin the
unit (bits), the prior (Jeffreys), the direction, and the one property that makes the
channel admissible in a benchmark: a construct never contributes to the profile that
scores it.
"""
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


def test_withdrawing_the_query_equals_deleting_its_reference_row():
    references = _junctions(90, AA, seed=7)
    groups = [np.arange(0, 40), np.arange(40, 70), np.arange(70, 90)]
    values = [f"TRBV{1 + i % 11}*01" for i in range(90)]
    held = panel_evidence([references[12]], references, groups,
                          query_values=[values[12]], reference_values=values)
    shrunk = [np.arange(0, 39), np.arange(39, 69), np.arange(69, 89)]
    absent = panel_evidence([references[12]], references[:12] + references[13:], shrunk,
                            query_values=[values[12]], reference_values=values[:12] + values[13:])
    assert np.allclose(held, absent)


def test_a_duplicated_query_junction_is_withdrawn_at_its_full_multiplicity():
    references = _junctions(40, AA, seed=9)
    references[5] = references[0]
    references[30] = references[0]
    groups = [np.arange(0, 20), np.arange(20, 40)]
    held = panel_evidence([references[0]], references, groups)
    keep = [i for i in range(40) if i not in (0, 5, 30)]
    absent = panel_evidence([references[0]], [references[i] for i in keep],
                            [np.arange(0, 18), np.arange(18, 37)])
    assert np.allclose(held, absent)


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


def test_the_v_channel_withdraws_the_records_own_gene_not_the_querys():
    # The withdrawn records share the query's junction but not its V gene, so the
    # channel has to take each record out of the category it actually occupies.
    references = _junctions(30, AA, seed=13)
    references[0] = references[1]
    values = ["TRBV7-9*01"] + ["TRBV20-1*01"] * 29
    groups = [np.arange(0, 15), np.arange(15, 30)]
    held = panel_evidence([references[0]], references, groups,
                          query_values=["TRBV7-9*01"], reference_values=values)
    absent = panel_evidence([references[0]], references[2:], [np.arange(0, 13), np.arange(13, 28)],
                            query_values=["TRBV7-9*01"], reference_values=values[2:])
    assert np.allclose(held, absent)


def test_evidence_is_a_jeffreys_smoothed_log_odds_in_bits():
    # One position, one reference each side, so the whole statistic is one ratio.
    references = ["CASWYF", "CASDYF"]
    groups = [np.array([0]), np.array([1])]
    bits = panel_evidence(["CASWYF"], references, groups)
    # The query's own record is withdrawn, so target 0 has an empty profile and target 1
    # holds one D at the position; both sides are the prior over the alphabet.
    expected = np.log2(ALPHA / (20 * ALPHA)) - np.log2(ALPHA / (1 + 20 * ALPHA))
    assert bits[0, 0] == pytest.approx(expected)
