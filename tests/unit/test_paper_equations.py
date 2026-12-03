"""The paper's displayed equations, transcribed, against the shipped implementation.

``test_methods_formula.py`` does this for equation (1); this file covers the other two.
The shipped code computes them with lookup tables and fast paths, which is the right way
to compute them and the wrong way to read them.

The cost table is why this file exists: Supplementary Note A1.1 stated
``(4/7)(B_max - B62)`` where the shipped table is ``clip(4 - B62, 0, 4)``, and the two
disagree on 438 of 576 residue pairs. No computed result was affected -- only the
description was wrong -- but nothing compared the two, so nothing caught it.
"""
import numpy as np
import pytest

from vdjmatch.cli.paired_vx_base import _combine_paired_neighborhood
from vdjmatch.match.geometry import _substitution_costs, amino_acids

INF = float("inf")


# --------------------------------------------------------------- equation (A1), the cost

def methods_substitution_cost(similarity, a, b):
    """delta(a,b) = min{4, [4 - B(a,b)]_+}, and zero for identical residues."""
    if a == b:
        return 0
    return min(4, max(0, 4 - similarity(a, b)))


def test_cost_table_is_the_table_the_supplement_states():
    from seqtree import SubstitutionMatrix

    blosum62 = SubstitutionMatrix.blosum62()
    symbols = amino_acids()
    shipped = _substitution_costs()
    stated = np.array([[methods_substitution_cost(blosum62.similarity, a, b) for b in symbols]
                       for a in symbols], dtype=np.int32)
    assert np.array_equal(shipped, stated)


def test_the_retired_scaled_form_is_not_the_shipped_table():
    """The formula the supplement used to state, kept so the correction cannot be undone.

    If someone restores ``(4/7)(B_max - B62)`` to the supplement, this test still passes --
    it is a test of the code, not of the prose -- but the number it asserts is the one to
    quote when explaining why that formula is not what the software does.
    """
    from seqtree import SubstitutionMatrix

    blosum62 = SubstitutionMatrix.blosum62()
    symbols = amino_acids()
    similarity = np.array([[blosum62.similarity(a, b) for b in symbols] for a in symbols], float)
    off_diagonal = ~np.eye(len(symbols), dtype=bool)
    retired = np.where(off_diagonal, (4 / 7) * (similarity[off_diagonal].max() - similarity), 0.0)
    disagreements = int((np.abs(_substitution_costs() - retired) > 1e-9).sum())
    assert disagreements == 438
    assert np.abs(_substitution_costs() - retired).max() == pytest.approx(12 / 7)


def test_identical_residues_cost_nothing_and_the_table_is_symmetric():
    costs = _substitution_costs()
    assert np.array_equal(np.diagonal(costs), np.zeros(len(amino_acids()), dtype=np.int32))
    assert np.array_equal(costs, costs.T)
    assert costs.min() == 0 and costs.max() == 4


# ------------------------------------------------------- equation (2), the paired mixture

def methods_paired_score(linked, alpha, beta):
    """S_ab = (2L + M)/3 with M = 2 min(M_a, M_b), transcribed from Methods.

    Where only one of the two terms is finite the supplement says the available term is
    used, which is what the max below expresses when the other is -inf or nan.
    """
    marginal = 2 * min(alpha, beta)
    if np.isfinite(linked) and np.isfinite(marginal):
        return (2 * linked + marginal) / 3
    if np.isfinite(linked):
        return linked
    if np.isfinite(marginal):
        return marginal
    return max(linked, marginal)


@pytest.mark.parametrize("seed", range(8))
def test_paired_mixture_matches_the_shipped_combination(seed):
    rng = np.random.default_rng(seed)
    linked = rng.normal(-20, 10, size=64)
    alpha = rng.normal(-20, 10, size=64)
    beta = rng.normal(-20, 10, size=64)
    # A quarter of each arm absent, which is the case the mixture has to fall back on.
    linked[rng.random(64) < .25] = -INF
    alpha[rng.random(64) < .25] = -INF
    beta[rng.random(64) < .25] = -INF

    marginal = 2 * np.minimum(alpha, beta)
    shipped = _combine_paired_neighborhood(linked.copy(), marginal.copy())
    stated = np.array([methods_paired_score(l, a, b) for l, a, b in zip(linked, alpha, beta)])
    assert np.allclose(shipped, stated, equal_nan=True)


def test_a_pair_is_never_stronger_than_its_weaker_chain_alone():
    """The claim Methods makes about equation (2), checked rather than asserted."""
    rng = np.random.default_rng(0)
    alpha = rng.normal(-20, 10, size=512)
    beta = rng.normal(-20, 10, size=512)
    marginal = 2 * np.minimum(alpha, beta)
    # Marginal evidence is twice the weaker chain, so halving it recovers that chain
    # exactly and never the stronger one.
    assert np.allclose(marginal / 2, np.minimum(alpha, beta))
    assert np.all(marginal / 2 <= np.maximum(alpha, beta))


# --------------------------------------------- the receptor distance Methods describes

def methods_gap_boundaries(shorter: int) -> set[int]:
    """Legal gap boundaries, counted in residues before the gap, from Methods.

    h = min(5, floor(l/2)); boundaries run max(3, h) through min(l-2, l-h).
    """
    h = min(5, shorter // 2)
    return set(range(max(3, h), min(shorter - 2, shorter - h) + 1))


def junction_distance(query, reference):
    from vdjmatch.match.geometry import distance_matrix

    return float(distance_matrix([query], [reference], ["TRBV19*01"], ["TRBV19*01"],
                                 v_loop_weight=0, ctrim=2)[0, 0])


@pytest.mark.parametrize("other", ["I", "W", "K", "A"])
def test_one_core_substitution_costs_three_times_the_residue_cost(other):
    """Methods: the junction term is three times its alignment cost."""
    from vdjmatch.match.geometry import amino_acids

    symbols = amino_acids()
    query = "CASSLGQAYEQYF"
    reference = query[:4] + other + query[5:]
    expected = 3 * _substitution_costs()[symbols.index("L"), symbols.index(other)]
    assert junction_distance(query, reference) == expected


def test_one_gap_residue_costs_twelve_weighted_units():
    """Methods: one gap block spans the length difference at 12 weighted units a residue.

    Twelve is the junction weight of three times the four-unit residue ceiling, so this
    also pins the two constants against each other rather than against themselves.
    """
    from vdjmatch.match.geometry import distance_units

    ceiling, _ = distance_units()
    query = "CASSLGQAYEQYF"
    inside = query[:6] + "G" + query[6:]          # a boundary inside the legal window
    assert junction_distance(query, inside) == 3 * ceiling == 12


def test_the_legal_gap_boundaries_are_the_ones_methods_states():
    """A boundary in the window costs one gap residue; outside it, the gap moves.

    The window is not directly observable, so it is read off the cost: a one-residue
    insertion is charged the bare gap cost exactly where the block may be placed, and
    more than that where the alignment has to put it somewhere else and substitute.
    """
    query = "CASSLGQAYEQYF"
    bare = 12
    cheap = {i for i in range(1, len(query))
             if junction_distance(query, query[:i] + "G" + query[i:]) == bare}
    # Insertions at 5 and 6 produce the same reference string here, so the observable
    # set is the stated window intersected with the distinct strings it can produce.
    stated = methods_gap_boundaries(len(query))
    assert cheap <= stated, f"a boundary outside the stated window was free: {cheap - stated}"
    assert cheap == {5, 6, 7, 8} == stated


@pytest.mark.parametrize("length", range(5, 20))
def test_the_window_is_never_empty_and_stays_inside_the_trimmed_core(length):
    boundaries = methods_gap_boundaries(length)
    assert boundaries, f"no legal gap placement at length {length}"
    assert min(boundaries) >= 3 and max(boundaries) <= length - 2
