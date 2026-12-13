"""Per-IMGT-position contact weights for the aligned V-loop term.

The deployed paired score multiplies whole loop regions by three constants that appear in
no publication and that the neighbourhood path does not apply. These tests pin the
measurement that replaces them: that a column index really is an IMGT position, that the
weights are a declared statistic of the shipped atlas rather than a chosen shape, and --
the property that makes the arm comparable with the baseline at all -- that weighting
changes which allele pairs are far apart without changing how far apart alleles are in
total.
"""
from hashlib import sha256
from importlib.resources import files
import json

import numpy as np
import pytest

from vdjmatch.match.contacts import (
    LOOP_START, PARTNERS, PSEUDOCOUNT, STATISTICS, column_weights, contact_counts,
    load_atlas, loop_columns,
)
from vdjmatch.match.geometry import (
    _v_loop_groups, distance_matrix, precompute_v_loop_distances,
)

WIDTHS = {"cdr1": 12, "cdr2": 10, "cdr25": 6}
JUNCTIONS = ["CASSIRSSYEQYF", "CASSLAPGATNEKLFF", "CASSPGQGAYEQYF"]
GENES = ["TRBV19*01", "TRBV7-9*01", "TRBV28*01"]


def test_shipped_contact_assets_match_provenance():
    contacts = files("vdjmatch.resources") / "contacts"
    expected = json.loads((contacts / "provenance.json").read_text())["files"]
    names = {
        "imgt-contact-coverage.tsv", "imgt-contact-pairs.tsv",
        "imgt-contact-positions.tsv", "imgt-aligned-v.tsv",
    }
    assert names == expected.keys()
    for name in sorted(names):
        assert sha256((contacts / name).read_bytes()).hexdigest() == expected[name], name


def test_a_loop_column_is_an_imgt_position():
    """CDR1 is IMGT 27-38, CDR2 is 56-65, CDR2.5 is 81-86, and the fields concatenate."""
    columns = loop_columns(WIDTHS)
    assert columns[:12] == list(range(27, 39))
    assert columns[12:22] == list(range(56, 66))
    assert columns[22:] == list(range(81, 87))
    assert LOOP_START == {"cdr1": 27, "cdr2": 56, "cdr25": 81}


def test_the_extra_mouse_tra_column_runs_past_the_de_loop():
    """Mouse TRA carries a seven-wide CDR2.5; the surplus column is named, not hidden."""
    columns = loop_columns({**WIDTHS, "cdr25": 7})
    assert columns[-2:] == [86, 87]
    weights = column_weights("mouse", "TRA", "peptide", {**WIDTHS, "cdr25": 7})
    assert len(weights) == 29
    # IMGT 87 is not in the atlas, so it takes the smoothing floor rather than vanishing.
    assert 0 < weights[-1] <= min(w for w in weights if w > 0) + 1e-9


def test_the_atlas_covers_both_species_both_loci_and_all_three_partners():
    atlas = load_atlas()
    assert set(atlas["partner"]) == set(PARTNERS)
    for species in ("human", "mouse"):
        for locus in ("TRA", "TRB"):
            for partner in PARTNERS:
                contacts, structures, eligible = contact_counts(species, locus, partner)
                assert contacts and structures and eligible > 0
                assert set(structures) == set(contacts)


def test_the_measured_shape_is_the_one_structural_biology_reports():
    """CDR2 faces the restriction element; CDR1 faces the antigen. Measured, not assumed."""
    peptide, _, _ = contact_counts("human", "TRB", "peptide")
    mhc, _, _ = contact_counts("human", "TRB", "mhc")
    cdr1 = range(27, 39)
    cdr2 = range(56, 66)
    assert sum(mhc.get(p, 0) for p in cdr2) > 5 * sum(peptide.get(p, 0) for p in cdr2)
    assert sum(peptide.get(p, 0) for p in cdr1) > sum(peptide.get(p, 0) for p in cdr2)


@pytest.mark.parametrize("statistic", STATISTICS)
@pytest.mark.parametrize("partner", PARTNERS)
def test_the_weights_have_mean_one_and_no_zero(statistic, partner):
    weights = column_weights("human", "TRB", partner, WIDTHS, statistic=statistic)
    assert len(weights) == 28
    assert sum(weights) == pytest.approx(28)
    # Jeffreys: a position never seen in contact is cheap, never free.
    assert min(weights) > 0


def test_the_two_statistics_are_different_quantities():
    prevalence = column_weights("human", "TRB", "peptide", WIDTHS, statistic="prevalence")
    mass = column_weights("human", "TRB", "peptide", WIDTHS, statistic="mass")
    assert prevalence != pytest.approx(mass)
    # Both rank IMGT 37 first: the CDR1 tip is the antigen-facing position either way.
    assert np.argmax(prevalence) == np.argmax(mass) == loop_columns(WIDTHS).index(37)


def test_restricting_to_one_mhc_class_changes_the_weights():
    pooled = column_weights("human", "TRB", "mhc", WIDTHS)
    one = column_weights("human", "TRB", "mhc", WIDTHS, mhc_class="MHCII")
    assert pooled != pytest.approx(one)
    _, _, eligible = contact_counts("human", "TRB", "mhc")
    _, _, one_class = contact_counts("human", "TRB", "mhc", mhc_class="MHCII")
    assert one_class < eligible


def test_the_pseudocount_is_the_one_the_rest_of_the_package_uses():
    assert PSEUDOCOUNT == 0.5


@pytest.mark.parametrize("partner", PARTNERS)
def test_weighting_preserves_the_block_mass_it_redistributes(partner):
    """Shape, not scale: the V term must not grow louder against the junction term."""
    plain = precompute_v_loop_distances()
    weighted = precompute_v_loop_distances(contact_partner=partner)
    for locus in ("TRA", "TRB"):
        _, flat = plain["tables"][locus]
        _, shaped = weighted["tables"][locus]
        assert shaped.shape == flat.shape
        assert shaped.sum() == pytest.approx(flat.sum(), rel=1e-3)
        assert not np.array_equal(shaped, flat)


def test_weighting_reorders_the_alleles_it_is_meant_to_reorder():
    unit = np.asarray(distance_matrix(JUNCTIONS, JUNCTIONS, GENES, GENES,
                                      v_loop_distances=precompute_v_loop_distances()))
    pairing = np.asarray(distance_matrix(
        JUNCTIONS, JUNCTIONS, GENES, GENES,
        v_loop_distances=precompute_v_loop_distances(contact_partner="opposite_chain")))
    assert np.array_equal(np.diag(unit), np.diag(pairing))  # identity stays free
    assert not np.array_equal(unit, pairing)
    assert (unit >= 0).all() and (pairing >= 0).all()


@pytest.mark.parametrize("partner", PARTNERS)
def test_the_weighting_does_not_depend_on_who_else_is_in_the_batch(partner):
    """A distance between two receptors cannot depend on the rest of the call.

    The scale that preserves the block's mass is read off the whole locus once, inside
    :func:`precompute_v_loop_distances`, and multiplied into the weights. Deriving it from
    the realised table instead would make a pair's cost move when another allele joins the
    batch, which is the defect this pins.
    """
    context = precompute_v_loop_distances(contact_partner=partner)
    weights = context["contact_weights"]["TRB"]
    model, costs = context["model"], context["costs"]
    alleles, whole = context["tables"]["TRB"]
    pair = ["TRBV19*01", "TRBV7-9*01"]
    small, small_index = _v_loop_groups(pair, model, costs, column_weights=weights)
    larger, larger_index = _v_loop_groups(pair + ["TRBV2*01", "TRBV6-5*01"], model, costs,
                                          column_weights=weights)
    assert small[small_index[0], small_index[1]] == larger[larger_index[0], larger_index[1]]
    selected = np.searchsorted(alleles, sorted(set(pair)))
    assert np.array_equal(small, whole[np.ix_(selected, selected)])


def test_the_measured_correction_replaces_the_region_weights_in_the_cli_path():
    """`scored-fixed-target --contact-partner` must reach a different correction, not the same one."""
    from vdjmatch.match.score_rule import _regional_corrections

    deployed = _regional_corrections(precompute_v_loop_distances(), "TRB")[1]
    measured = _regional_corrections(
        precompute_v_loop_distances(contact_partner="peptide"), "TRB")[1]
    assert measured.shape == deployed.shape
    assert not np.allclose(measured, deployed)
    # The deployed correction only scales whole regions, so it cannot change a pair whose
    # loops differ in one region alone by anything but that region's weight; the measured
    # one moves weight between columns, so both corrections must still vanish on identity.
    assert np.allclose(np.diag(measured), 0) and np.allclose(np.diag(deployed), 0)


def test_the_context_records_which_arm_built_it():
    context = precompute_v_loop_distances(contact_partner="mhc", contact_statistic="mass",
                                          mhc_class="MHCI")
    assert context["contact_partner"] == "mhc"
    assert context["contact_statistic"] == "mass"
    assert context["mhc_class"] == "MHCI"
    assert precompute_v_loop_distances()["contact_partner"] is None


@pytest.mark.parametrize("call, message", [
    (lambda: column_weights("human", "TRB", "elbow", WIDTHS), "contact partner"),
    (lambda: column_weights("human", "TRB", "mhc", WIDTHS, statistic="vibes"), "statistic"),
    (lambda: column_weights("rhesus", "TRB", "mhc", WIDTHS), "no rhesus TRB mhc rows"),
    (lambda: column_weights("human", "TRB", "mhc", WIDTHS, mhc_class="MHCIII"),
     "for MHC class MHCIII"),
    (lambda: loop_columns({"cdr1": 12, "cdr2": 10}), "widths are required"),
])
def test_an_unmeasurable_request_is_refused(call, message):
    with pytest.raises(ValueError, match=message):
        call()


def test_a_malformed_weight_vector_is_refused():
    from vdjmatch.match.geometry import _substitution_costs, _v_loop_groups, load_v_loops

    model = load_v_loops("human")
    costs = _substitution_costs("full", "vdjam")
    for bad in ([1.0] * 27, [1.0] * 29, [-1.0] + [1.0] * 27, [float("nan")] + [1.0] * 27):
        with pytest.raises(ValueError, match="per aligned V-loop column"):
            _v_loop_groups(GENES, model, costs, column_weights=bad)
