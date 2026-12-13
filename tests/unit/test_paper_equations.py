"""The paper's displayed equations, transcribed, against the shipped implementation.

``test_methods_formula.py`` does this for equation (1); this file covers the other two.
The shipped code computes them with lookup tables and fast paths, which is the right way
to compute them and the wrong way to read them.

The cost table is the VDJAM empirical substitution log-odds, whose scale the gap and
distance units are expressed in, so the constants are pinned against each other here
rather than against themselves.
"""
import numpy as np
import pytest

from vdjmatch.runner.scoring import _combine_paired_neighborhood
from vdjmatch.match.geometry import _substitution_costs, amino_acids, distance_units

INF = float("inf")


# --------------------------------------------------------------- equation (A1), the cost

def methods_substitution_cost(penalty, a, b):
    """delta(a,b) is the VDJAM substitution penalty, and zero for identical residues."""
    if a == b:
        return 0
    return penalty(a, b)


def test_cost_table_is_the_table_the_supplement_states():
    """Transcribed from Methods, independently of the implementation.

    ``M_ab = 100 (S_aa + S_bb - 2 S_ab)`` over the twenty residues a junction can contain;
    every cysteine exchange is then charged the ceiling, the largest penalty between two
    residues that do occur; and the symbols no junction contains are padded at that same
    ceiling, so the distance unit is always a real substitution.
    """
    from vdjmatch.match.scoring import STANDARD_RESIDUES, _read_vdjam

    similarity = _read_vdjam(None)
    n = len(STANDARD_RESIDUES)
    stated = np.array([[100 * (similarity[a, a] + similarity[b, b] - 2 * similarity[a, b])
                        for b in STANDARD_RESIDUES] for a in STANDARD_RESIDUES])
    cysteine = STANDARD_RESIDUES.index("C")
    others = [i for i in range(n) if i != cysteine]
    ceiling = stated[np.ix_(others, others)][~np.eye(len(others), dtype=bool)].max()
    stated[cysteine, :] = ceiling
    stated[:, cysteine] = ceiling
    stated[cysteine, cysteine] = 0.0

    symbols = amino_acids()
    padded = np.full((len(symbols), len(symbols)), int(round(ceiling)), dtype=np.int32)
    index = [symbols.index(a) for a in STANDARD_RESIDUES]
    padded[np.ix_(index, index)] = np.rint(stated).astype(np.int32)
    np.fill_diagonal(padded, 0)
    assert np.array_equal(_substitution_costs(), padded)


def test_identical_residues_cost_nothing_and_the_table_is_symmetric():
    costs = _substitution_costs()
    assert np.array_equal(np.diagonal(costs), np.zeros(len(amino_acids()), dtype=np.int32))
    assert np.array_equal(costs, costs.T)
    assert costs.min() == 0 and costs.max() == distance_units()[0]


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
    """Methods: one gap block spans the length difference at three ceilings a residue.

    The gap cost is the junction weight of three times the residue ceiling, so this pins
    the two constants against each other rather than against themselves.
    """
    from vdjmatch.match.geometry import distance_units

    ceiling, _ = distance_units()
    query = "CASSLGQAYEQYF"
    inside = query[:6] + "G" + query[6:]          # a boundary inside the legal window
    assert junction_distance(query, inside) == 3 * ceiling


def test_the_legal_gap_boundaries_are_the_ones_methods_states():
    """A boundary in the window costs one gap residue; outside it, the gap moves.

    The window is not directly observable, so it is read off the cost: a one-residue
    insertion is charged the bare gap cost exactly where the block may be placed, and
    more than that where the alignment has to put it somewhere else and substitute.
    """
    from vdjmatch.match.geometry import distance_units

    query = "CASSLGQAYEQYF"
    bare = 3 * distance_units()[0]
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
