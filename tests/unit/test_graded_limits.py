"""The deployed score, Hamming matching and exact matching on one parameter.

``graded_costs(discreteness)`` runs from the deployed substitution geometry at 0 to
plain mismatch counting at 1. These tests pin the two limits, because the claim that
exact and one-mismatch matching are settings of this rule rather than separate
programs is only worth making if the arithmetic actually collapses.
"""
import numpy as np
import pytest

from vdjmatch.match.geometry import (
    _substitution_costs, distance_matrix, distance_units, graded_costs,
    precompute_v_loop_distances,
)

# Methods charges three times the trimmed junction cost; the trim is three residues
# at the N terminus and two at the C terminus under the deployed ctrim.
JUNCTION_WEIGHT = 3
TRIM = (3, -2)


def _trimmed(sequence):
    return sequence[TRIM[0]:TRIM[1]]


def _hamming(left, right):
    assert len(left) == len(right)
    return sum(a != b for a, b in zip(left, right))


def test_graded_costs_endpoints_are_the_two_tables():
    assert np.array_equal(graded_costs(0), _substitution_costs())
    assert np.array_equal(graded_costs(1), _substitution_costs(matrix="unit"))


def test_graded_costs_stays_integral_and_zero_on_the_diagonal():
    for discreteness in (0.25, 0.5, 0.75):
        table = graded_costs(discreteness)
        assert table.dtype == np.int32
        assert np.array_equal(np.diag(table), np.zeros(len(table)))
        assert table.min() >= 0


@pytest.mark.parametrize("bad", [-0.1, 1.1, float("nan"), True, "half"])
def test_graded_costs_rejects_values_outside_the_axis(bad):
    with pytest.raises(ValueError):
        graded_costs(bad)


def _unit_distances(query, references, gene="TRBV19*01"):
    context = precompute_v_loop_distances(species="human", matrix="unit")
    rows = distance_matrix([query], references, [gene], [gene] * len(references),
                           species="human", matrix="unit", v_loop_distances=context)
    return np.asarray(rows)[0]


MUTANTS = {
    "CASSLAPGATNEKLFF": ["CASSLAPGATNEKLFF", "CASSLAPGATWEKLFF", "CASSLAPWATWEKLFF",
                         "CWSSLAPGATNEKLFF", "CASSLAPGATNEKLWW"],
    "CASSIRSSYEQYF": ["CASSIRSSYEQYF", "CASSIRWSYEQYF", "CWSSIRWSYEQWF"],
}


@pytest.mark.parametrize("query,references", MUTANTS.items())
def test_discrete_limit_is_hamming_on_the_trimmed_junction(query, references):
    """At discreteness 1 the distance counts mismatches, nothing else."""
    scale = distance_units(_substitution_costs(matrix="unit"))[0]
    distances = _unit_distances(query, references)
    expected = [JUNCTION_WEIGHT * scale * _hamming(_trimmed(query), _trimmed(reference))
                for reference in references]
    assert list(distances) == expected


@pytest.mark.parametrize("query,references", MUTANTS.items())
def test_zero_radius_at_the_discrete_limit_accepts_exactly_the_identical_junctions(query, references):
    """Radius zero is exact matching: the other end of the same axis."""
    distances = _unit_distances(query, references)
    accepted = {reference for reference, distance in zip(references, distances) if distance == 0}
    assert accepted == {reference for reference in references if _trimmed(reference) == _trimmed(query)}


@pytest.mark.parametrize("query,references", MUTANTS.items())
def test_one_mismatch_radius_at_the_discrete_limit_is_the_hamming_one_neighbourhood(query, references):
    scale = distance_units(_substitution_costs(matrix="unit"))[0]
    distances = _unit_distances(query, references)
    radius = JUNCTION_WEIGHT * scale
    accepted = {reference for reference, distance in zip(references, distances) if distance <= radius}
    assert accepted == {reference for reference in references
                        if _hamming(_trimmed(query), _trimmed(reference)) <= 1}


def test_deployed_geometry_is_not_the_discrete_one():
    """The axis would be vacuous if both ends agreed; this is the contrast it buys."""
    query = "CASSLAPGATNEKLFF"
    references = ["CASSLAPGATWEKLFF", "CASSLAPGATDEKLFF"]
    context = precompute_v_loop_distances(species="human")
    deployed = np.asarray(distance_matrix([query], references, ["TRBV19*01"], ["TRBV19*01"] * 2,
                                          species="human", v_loop_distances=context))[0]
    assert deployed[0] != deployed[1]
    assert len(set(_unit_distances(query, references))) == 1
