"""The germline term scores a little past the loop boundaries, where the structures say to.

The deployed V term sums CDR1, CDR2 and CDR2.5 and stops. The atlas records MHC contacts a
residue or two beyond them, and those positions have never been scored by anything. This is
an *addition*, not the reweighting of §10.1 that regressed -- these tests pin that
distinction, pin that membership is decided by the shipped column mapping rather than by the
atlas's own region labels, and pin that the extension cannot make two identical receptors
differ.
"""
import numpy as np
import pytest

from vdjmatch.match.contacts import LOOP_START, loop_columns, mhc_facing_extension
from vdjmatch.match.geometry import precompute_v_loop_distances

WIDTHS = {"cdr1": 12, "cdr2": 10, "cdr25": 6}
STRATA = [(s, l) for s in ("human", "mouse") for l in ("TRA", "TRB")]


@pytest.mark.parametrize("species,locus", STRATA)
def test_the_extension_never_repeats_a_column_the_loops_already_score(species, locus):
    positions, weights = mhc_facing_extension(species, locus, WIDTHS)
    assert positions, "every stratum has at least one MHC-facing position outside the loops"
    assert not set(positions) & set(loop_columns(WIDTHS))
    assert len(weights) == len(positions)
    assert np.mean(weights) == pytest.approx(1.0)
    assert min(weights) > 0


@pytest.mark.parametrize("species,locus", STRATA)
def test_position_55_is_selected_everywhere(species, locus):
    """Measured: the residue immediately before CDR2 faces MHC in all four strata."""
    positions, _ = mhc_facing_extension(species, locus, WIDTHS)
    assert LOOP_START["cdr2"] - 1 == 55
    assert 55 in positions


def test_membership_follows_the_column_mapping_not_the_region_label():
    """82 and 84 are labelled FR3 but a six-wide CDR2.5 already covers them."""
    import polars as pl

    from vdjmatch.match.contacts import load_atlas

    labelled_fr = load_atlas().filter(
        (pl.col("species") == "human") & (pl.col("locus") == "TRA")
        & (pl.col("partner") == "mhc") & (pl.col("structures") >= 10)
        & (pl.col("imgt_region") == "FR3"))["imgt_position"].to_list()
    assert 82 in labelled_fr, "the atlas does label 82 as FR3"
    assert 82 in loop_columns(WIDTHS), "but the six-wide CDR2.5 field covers it"
    assert 82 not in mhc_facing_extension("human", "TRA", WIDTHS)[0]
    # A narrower CDR2.5 stops covering it, and then it is selected -- the rule is the
    # mapping, so it follows the widths rather than a hard-coded list.
    narrow = dict(WIDTHS, cdr25=1)
    assert 82 not in loop_columns(narrow)
    assert 82 in mhc_facing_extension("human", "TRA", narrow)[0]


@pytest.mark.parametrize("species", ["human", "mouse"])
def test_the_extension_only_ever_adds_distance_and_never_to_a_pair_of_equals(species):
    base = precompute_v_loop_distances(species=species)
    extended = precompute_v_loop_distances(species=species, v_regions="cdr12plus-mhc")
    for locus in ("TRA", "TRB"):
        alleles_b, d_base = base["tables"][locus]
        alleles_e, d_ext = extended["tables"][locus]
        assert np.array_equal(alleles_b, alleles_e)
        added = d_ext.astype(int) - d_base.astype(int)
        assert added.min() >= 0, "a cost table cannot be made negative by scoring more of it"
        assert added.sum() > 0, "the extension must reach this locus"
        assert np.array_equal(np.diag(added), np.zeros(len(added), dtype=added.dtype))


def test_it_is_an_addition_not_a_reweighting():
    """The regressing arm redistributed the block's mass; this one enlarges the block."""
    base = precompute_v_loop_distances(species="human")
    reweighted = precompute_v_loop_distances(species="human", contact_partner="mhc")
    extended = precompute_v_loop_distances(species="human", v_regions="cdr12plus-mhc")
    for locus in ("TRA", "TRB"):
        b = base["tables"][locus][1].sum(dtype=np.float64)
        r = reweighted["tables"][locus][1].sum(dtype=np.float64)
        e = extended["tables"][locus][1].sum(dtype=np.float64)
        assert r == pytest.approx(b, rel=0.02), "reweighting preserves the block's mass"
        assert e > b * 1.05, "the extension adds mass, because it adds positions"


def test_an_unreachable_floor_is_refused_rather_than_silently_empty():
    with pytest.raises(ValueError, match="supporting structures"):
        mhc_facing_extension("human", "TRA", WIDTHS, min_structures=10_000)
    with pytest.raises(ValueError, match="at least one supporting structure"):
        mhc_facing_extension("human", "TRA", WIDTHS, min_structures=0)


def test_the_region_family_is_validated():
    with pytest.raises(ValueError, match="v_regions must be"):
        precompute_v_loop_distances(species="human", v_regions="cdr12plus-peptide")
