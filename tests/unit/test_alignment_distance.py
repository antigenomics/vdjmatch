from math import inf

import pytest

from vdjmatch.match.alignment import alignment_distance, regional_distance


def test_full_junction_hamming_and_levenshtein_endpoints():
    assert alignment_distance("CASSF", "CATTF") == 2
    assert alignment_distance("CASSF", "CASF") == inf
    assert alignment_distance("CASSF", "CASF", gap_length=float) == 1
    assert alignment_distance("CASSF", "CASSF", gap_length=float) == 0


def test_weighted_regions_and_residue_dependent_gap_cost():
    options = {"gap_length": lambda length: 1 + length,
               "deleted_residues": lambda segment: segment.count("B")}
    assert alignment_distance("ABCA", "AA", **options) == 4
    assert alignment_distance("AA", "ABCA", **options) == 4
    assert regional_distance(
        [("ABC", "AXC", 2, {}), ("BC", "B", 1, {"gap_length": float})],
        v_pairs=[("V1", "V2")], v_penalty=4,
    ) == 7
    assert regional_distance([("ABC", "BC", 0, {})]) == 0
    assert regional_distance([], v_pairs=[("V1", "V2")], v_penalty=inf) == inf


def test_nonlinear_gap_charges_maximal_runs():
    def quadratic(length):
        return length**2

    assert alignment_distance("A", "ABA", gap_length=quadratic) == 3
    assert alignment_distance("A", "AA", gap_length=quadratic) == 1
    assert alignment_distance("AA", "ABA", gap_length=quadratic) == 1


def test_blosum62_costs_and_invalid_options():
    assert alignment_distance("CASSF", "CASSF", substitution="blosum62") == 0
    assert alignment_distance("CASSF", "CTSSF", substitution="blosum62") > 0
    with pytest.raises(ValueError, match="nonnegative"):
        alignment_distance("A", "B", substitution=lambda left, right: -1)
    with pytest.raises(ValueError, match="gap-length"):
        alignment_distance("AA", "A", deleted_residues=len)
