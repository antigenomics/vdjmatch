"""The matching rules this score offers are settings, and these pin what each one is.

Database matching and mock-panel matching run the same geometry, so one menu covers
both: exact junction identity, a Hamming ball, a Levenshtein ball, each of those
with or without a required V identity, and the deployed substitution score. They
differ in the substitution table, the edit budget and the gene predicate, never in
the program. ``test_graded_limits`` pins the substitution axis; this pins the edit
budget and the gene gate, so that the menu in ``docs/cli.rst`` is checkable rather
than asserted.
"""
import pytest

from vdjmatch.config import GRADED_FAMILIES
from vdjmatch.match.scope import graded_family_params


def _budget(family, radius, factor):
    params, scale = graded_family_params(family, radius, factor)
    return dict(subs=params.max_subs, ins=params.max_ins, dels=params.max_dels,
                edits=params.max_total_edits, penalty=params.max_penalty, scale=scale)


@pytest.mark.parametrize("family", ("unit", "v-unit"))
def test_unit_family_at_radius_one_is_a_levenshtein_ball(family):
    """One substitution or one indel, and never both: Levenshtein distance one."""
    budget = _budget(family, 1, 1.0)
    assert budget == dict(subs=1, ins=1, dels=1, edits=1, penalty=1, scale=1.0)


@pytest.mark.parametrize("family", ("unit", "v-unit"))
def test_unit_family_below_one_collapses_to_exact_matching(family):
    """Every non-identity edit costs at least one, so a budget under one accepts none."""
    budget = _budget(family, 1, 0.5)
    assert (budget["subs"], budget["ins"], budget["dels"], budget["edits"]) == (0, 0, 0, 0)


def test_levenshtein_two_admits_two_edits_but_caps_indels():
    budget = _budget("unit", 2, 2.0)
    assert (budget["subs"], budget["edits"], budget["penalty"]) == (2, 2, 2)
    assert (budget["ins"], budget["dels"]) == (2, 2)


def test_v_gated_families_are_the_same_geometry_as_their_ungated_twins():
    """The V gate is a predicate on the hit, not a different distance."""
    for gated, plain in (("v-unit", "unit"), ("v-weighted", "weighted")):
        assert _budget(gated, 1, 1.0) == _budget(plain, 1, 1.0)


def test_v_gate_is_named_by_the_family_prefix():
    """How the aggregator decides to require V identity, pinned at its source."""
    assert {family for family in GRADED_FAMILIES if family.startswith("v-")} == {"v-unit", "v-weighted"}
    assert set(GRADED_FAMILIES) == {"unit", "v-unit", "weighted", "v-weighted"}


@pytest.mark.parametrize("bad", (-1.0, float("nan"), float("inf"), None, True))
def test_radius_factor_must_be_a_finite_nonnegative_number(bad):
    with pytest.raises(ValueError):
        graded_family_params("unit", 1, bad)


@pytest.mark.parametrize("radius", (0, 6, 1.5, True))
def test_radius_must_be_an_integer_within_the_supported_range(radius):
    with pytest.raises(ValueError):
        graded_family_params("unit", radius, 1.0)
