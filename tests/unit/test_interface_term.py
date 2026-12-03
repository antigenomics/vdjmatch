r"""The alpha--beta interface term, which exists only when both chains are scored together.

The structural atlas records 20,530 contacts between the two receptor chains and puts
15,316 of them in FR2 -- a region the aligned-loop term never scores. Reweighting each
chain's own loops by those contacts was measured and is worse than doing nothing, which is
the expected result once the contacts are known to sit outside the loops. What the atlas
supports instead is a term over the measured TRA--TRB *position pairs*:

.. math::

   d_{\alpha\beta}(x, y) \;=\; w_I \sum_{(p,q) \in I} f_{pq}\,
   \max\{\delta(x^\alpha_p, y^\alpha_p),\; \delta(x^\beta_q, y^\beta_q)\}

A contact is a joint property of two residues, so it is as broken as its worse half and
cannot be written as a sum of per-chain costs. These tests pin that, the mean-one weight
convention, the default-off contract, and the IMGT indexing the aligned table rests on.
"""
import csv

import numpy as np
import pytest

from vdjmatch.match.contacts import (aligned_v_table, interface_distance, interface_pairs)
from vdjmatch.match.geometry import _prepared_costs, distance_matrix, paired_distance_matrix
import vdjmatch

ALPHA = ["CAVRDSNYQLIW", "CAVNRDDKIIF"]
BETA = ["CASSIRSSYEQYF", "CASSLAPGATNEKLFF"]
ALPHA_V = ["TRAV12-2*01", "TRAV1-2*01"]
BETA_V = ["TRBV19*01", "TRBV6-5*01"]
OTHER_ALPHA_V = ["TRAV12-2*01", "TRAV8-4*01"]
OTHER_BETA_V = ["TRBV19*01", "TRBV28*01"]


def paired(**kwargs):
    return np.asarray(paired_distance_matrix(
        ALPHA, BETA, ALPHA, BETA, ALPHA_V, BETA_V, OTHER_ALPHA_V, OTHER_BETA_V, **kwargs))


@pytest.mark.parametrize("species", ["human", "mouse"])
def test_the_pair_weights_average_one_and_are_the_known_pairing_interface(species):
    pairs, weights = interface_pairs(species)
    assert len(pairs) == len(weights) >= 20
    assert sum(weights) == pytest.approx(len(weights))
    assert all(w > 0 for w in weights)
    # The heaviest pairs are the FR2 44/50 and FR3 103 positions on both chains, which is
    # the Valpha/Vbeta pairing interface as the structures describe it.
    heaviest = {p for _, p in sorted(zip(weights, pairs), reverse=True)[:4]}
    assert heaviest <= {(44, 44), (50, 50), (50, 103), (103, 50), (103, 44), (44, 103)}


def test_the_term_is_zero_between_identical_receptors_and_positive_otherwise():
    costs = _prepared_costs("full", "clipped", None)
    d = interface_distance("human", ALPHA_V, BETA_V, ALPHA_V, BETA_V, costs)
    assert np.allclose(np.diag(d), 0)
    other = interface_distance("human", ALPHA_V, BETA_V, OTHER_ALPHA_V, OTHER_BETA_V, costs)
    assert other[1, 1] > 0


def test_it_is_off_by_default_and_adds_only_when_switched_on():
    base = paired()
    assert np.array_equal(base, paired(interface_weight=0.0))
    on = paired(interface_weight=0.5)
    assert (on >= base).all() and (on > base).any()
    # A receptor against itself keeps distance zero however heavily the term is weighted.
    assert on[0, 0] == base[0, 0] == 0


def test_a_single_chain_rectangle_has_no_interface_term_to_take():
    """The term is absent on one chain by construction, not approximated there."""
    assert "interface_weight" not in distance_matrix.__kwdefaults__
    with pytest.raises(TypeError):
        distance_matrix(BETA, BETA, BETA_V, BETA_V, interface_weight=0.5)


def test_it_cannot_be_written_as_a_sum_of_two_per_chain_terms():
    """max of the two halves is not the sum, and that is the whole point of a pair term."""
    costs = _prepared_costs("full", "clipped", None)
    pairs, weights = interface_pairs("human")
    aligned = aligned_v_table("human")
    joint = interface_distance("human", ALPHA_V, BETA_V, OTHER_ALPHA_V, OTHER_BETA_V, costs)
    from vdjmatch.match.geometry import amino_acids
    index = {a: i for i, a in enumerate(amino_acids())}

    def marginal(chain, query_v, reference_v, locus, position):
        table = aligned[locus]
        q, r = table[query_v], table[reference_v]
        qi, ri = index.get(q[position - 1], -1), index.get(r[position - 1], -1)
        return 0.0 if qi < 0 or ri < 0 else float(costs[qi, ri])

    separable = sum(
        w * (marginal(0, ALPHA_V[1], OTHER_ALPHA_V[1], "TRA", p)
             + marginal(1, BETA_V[1], OTHER_BETA_V[1], "TRB", q))
        for w, (p, q) in zip(weights, pairs))
    assert joint[1, 1] < separable


def test_the_aligned_table_reproduces_the_shipped_loop_fields():
    """CDR1 at IMGT 27, CDR2 at 56, CDR2.5 at 81 -- the indexing the pairs depend on."""
    from pathlib import Path
    vloops = Path(vdjmatch.__file__).resolve().parent / "resources" / "vloops"
    starts = (27, 56, 81)
    for species in ("human", "mouse"):
        aligned = aligned_v_table(species)
        agree = disagree = 0
        with (vloops / f"{species}_v_loops.tsv").open() as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                sequence = aligned[row["locus"]].get(row["allele"])
                if sequence is None:
                    continue
                want = (row["cdr1"], row["cdr2"], row["cdr25"])
                got = tuple(sequence[s - 1:s - 1 + len(f)] for s, f in zip(starts, want))
                agree += got == want
                disagree += got != want
        # Mouse TRAV carries a handful of IMGT near-duplicates the release orders
        # differently; everything else is exact.
        assert agree >= 240 and disagree <= 6
