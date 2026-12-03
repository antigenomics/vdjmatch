r"""Whether the junction weighting applies is a fact about recombination, not about a lane.

The position weighting gains TRB and costs TRA on three independent benchmarks. Routing it
by which lane won would be selection on a benchmark outcome, which the project forbids. The
receptor itself supplies the rule: a **VJ** locus carries one contiguous non-templated
insert between a single V trim and a single J trim, so the V- and J-anchored retention
profile is nearly the whole description of the junction; a **VDJ** locus carries *two*
independent inserts flanking a templated D segment, so position-to-position variability is
genuinely structured and :func:`regions.ndn_weights` has shape to find.

These tests pin that the rule is read from the owning recombination model, and that under
``auto`` a paired rectangle shapes beta and leaves alpha alone.
"""
import pytest

from vdjmatch.match.regions import chain_type, has_d_segment, shapes_the_junction


@pytest.mark.parametrize("species", ["human", "mouse"])
def test_the_model_says_which_locus_recombines_through_a_d_segment(species):
    assert chain_type("TRA", species) == "VJ"
    assert chain_type("TRB", species) == "VDJ"
    assert not has_d_segment("TRA", species)
    assert has_d_segment("TRB", species)


@pytest.mark.parametrize("species", ["human", "mouse"])
def test_the_weighting_rule_is_exactly_that_fact(species):
    """No second criterion, so there is nothing a benchmark outcome could enter through."""
    for locus in ("TRA", "TRB"):
        assert shapes_the_junction(locus, species) is has_d_segment(locus, species)


def test_an_unknown_locus_is_refused_rather_than_guessed():
    with pytest.raises(Exception):
        chain_type("TRX", "human")


def test_auto_shapes_beta_and_leaves_alpha_alone_on_a_paired_rectangle():
    import numpy as np

    from vdjmatch.evalue.vx_fixed_target import recomputed_target

    q_seq = np.array([["CAVRDSNYQLIW", "CASSIRSSYEQYF"],
                      ["CAVNRDDKIIF", "CASSLAPGATNEKLFF"]])
    r_seq = np.array([["CAVRDSNYQLIW", "CASSIRSSYEQYF"],
                      ["CAVSLGGSNYKLTF", "CASSPAPGATNEKLFF"]])
    indices = ([["TRAV12-2*01", "TRAV1-2*01"], ["TRBV19*01", "TRBV6-5*01"]],
               [["TRAV12-2*01", "TRAV8-4*01"], ["TRBV19*01", "TRBV28*01"]])
    valid = (np.array([0, 1]), np.array([0, 1]))
    native = np.zeros((2, 2))
    correction = np.zeros((2, 2))

    def target(weighting):
        return recomputed_target("human", "vdjam", ("a", "b"), q_seq, r_seq, indices, valid,
                                 native.copy(), correction, position_weighting=weighting)

    uniform, auto, both = target("uniform"), target("auto"), target("ndn")
    # auto is neither of the two single settings: beta is shaped, alpha is not.
    assert not np.array_equal(auto, uniform)
    assert not np.array_equal(auto, both)
    # A receptor against itself stays at zero under every setting.
    assert uniform[0, 0] == auto[0, 0] == both[0, 0] == 0
