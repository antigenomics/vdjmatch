"""HV4 is measured as class-dependent, so the contact weights route on MHC class.

The aligned loop fields are fixed-width IMGT-gapped strings, so the last six columns of
the CDR2.5 field *are* IMGT 81-86 -- HV4, the fourth hypervariable region. The structural
atlas does not measure one HV4: it measures a different one per MHC class, and the
direction flips with the locus, so a class-pooled weight is an average over strata that
disagree rather than a summary of them.

These pin the measurement, not a preference. ``--score-mhc-class`` is unset by default and
pooling remains what every result before 4 December 2026 used.
"""
import pytest

from vdjmatch.cli.rule_options import rule_from_args
from vdjmatch.match.contacts import column_weights, load_atlas

WIDTHS = {"cdr1": 12, "cdr2": 10, "cdr25": 6}


def hv4(species, locus, mhc_class):
    """Total MHC-facing weight over IMGT 81-86, the HV4 columns."""
    return sum(column_weights(species, locus, "mhc", WIDTHS, mhc_class=mhc_class)[-6:])


@pytest.mark.parametrize("species,locus,heavier", [
    ("human", "TRA", "MHCI"),    # IMGT 82, 188 of 224 HV4 contacts on class I
    ("human", "TRB", "MHCII"),   # IMGT 84 over the class II beta1 helix
    ("mouse", "TRA", "MHCII"),   # IMGT 82 is all but absent on class I
    ("mouse", "TRB", "MHCI"),
])
def test_hv4_weight_is_class_dependent(species, locus, heavier):
    """Each stratum has its own HV4 mass, and which class is heavier depends on the locus."""
    lighter = "MHCII" if heavier == "MHCI" else "MHCI"
    assert hv4(species, locus, heavier) > hv4(species, locus, lighter)


def test_the_direction_flips_between_loci():
    """Not one global HV4 story: human TRA and human TRB disagree about which class."""
    assert hv4("human", "TRA", "MHCI") > hv4("human", "TRA", "MHCII")
    assert hv4("human", "TRB", "MHCII") > hv4("human", "TRB", "MHCI")


def test_pooling_is_never_the_class_weight():
    """A pooled weight lands between the strata, so it is wrong for both of them."""
    for species, locus in (("human", "TRA"), ("human", "TRB"),
                           ("mouse", "TRA"), ("mouse", "TRB")):
        pooled = hv4(species, locus, None)
        one, two = hv4(species, locus, "MHCI"), hv4(species, locus, "MHCII")
        assert min(one, two) < pooled < max(one, two), (species, locus)


def test_human_trb_hv4_is_underweighted_by_pooling():
    """The class II case the atlas is clearest about, as a number that must not drift."""
    assert hv4("human", "TRB", "MHCII") == pytest.approx(2.0397, abs=5e-4)
    assert hv4("human", "TRB", "MHCI") == pytest.approx(1.0493, abs=5e-4)
    assert hv4("human", "TRB", None) == pytest.approx(1.2373, abs=5e-4)


def test_mean_one_normalisation_survives_class_routing():
    """Routing changes the shape of the V term and not its scale, per class as per pool."""
    columns = sum(WIDTHS.values())
    for mhc_class in (None, "MHCI", "MHCII"):
        weights = column_weights("human", "TRB", "mhc", WIDTHS, mhc_class=mhc_class)
        assert sum(weights) == pytest.approx(columns)


def test_atlas_declares_both_classes_for_every_measured_stratum():
    """The class axis is a stratum the shipped atlas carries, not one this test invents."""
    strata = load_atlas().select("species", "locus", "partner", "mhc_class").unique()
    classes = strata.group_by("species", "locus", "partner").len()
    assert classes["len"].to_list() == [2] * classes.height


def test_rule_carries_the_class_and_defaults_to_pooled():
    """The shared rule group reports the axis, so a receipt records which stratum ran."""
    class Args:
        score_matrix, score_regions, score_position_weighting = "vdjam", "cdr12-fmu", "auto"
        score_mhc_class, score_interface_weight = None, 0.0

    assert rule_from_args(Args())["mhc_class"] is None
    Args.score_mhc_class = "MHCII"
    assert rule_from_args(Args())["mhc_class"] == "MHCII"
