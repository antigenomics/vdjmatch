r"""The two contact-defined framework regions, :math:`F_\mu` and :math:`F_\pi`.

The receptor is decomposed as IMGT decomposes it -- CDR1, CDR2, CDR3 and FR1--FR4 -- with no
CDR2.5 pseudo-loop. The framework enters the score only where structures put it at an
interface: :math:`F_\mu` is the MHC-contacting framework region, :math:`F_\pi` the pairing
framework region, a set of TRA--TRB position pairs.

These tests pin that membership follows the shipped column mapping rather than the atlas's
region labels, that dropping CDR2.5 moves its positions into :math:`F_\mu` where the
structures already put them, and that adding positions is a different operation from
reweighting the ones already scored -- the distinction between the arm that won and the arm
that regressed.
"""
import numpy as np
import pytest

from vdjmatch.match.contacts import (
    F_MU, F_PI, framework_contact_positions, interface_pairs, loop_columns,
)
from vdjmatch.match.geometry import precompute_v_loop_distances

#: IMGT CDR1 and CDR2 only: the decomposition with no CDR2.5.
CDR12 = {"cdr1": 12, "cdr2": 10, "cdr25": 0}
WITH_CDR25 = {"cdr1": 12, "cdr2": 10, "cdr25": 6}
STRATA = [(s, l) for s in ("human", "mouse") for l in ("TRA", "TRB")]


def test_the_regions_are_named_so_a_formula_can_refer_to_them():
    assert (F_MU, F_PI) == ("F_mu", "F_pi")


@pytest.mark.parametrize("species,locus", STRATA)
def test_f_mu_never_repeats_a_column_the_loops_already_score(species, locus):
    positions, weights = framework_contact_positions(species, locus, "mhc", CDR12)
    assert positions
    assert not set(positions) & set(loop_columns(CDR12))
    assert len(weights) == len(positions)
    assert np.mean(weights) == pytest.approx(1.0)
    assert min(weights) > 0


@pytest.mark.parametrize("species,locus", STRATA)
def test_position_55_is_in_f_mu_in_every_stratum(species, locus):
    """Measured, not chosen: the residue immediately before CDR2 faces MHC everywhere."""
    assert 55 in framework_contact_positions(species, locus, "mhc", CDR12)[0]


def test_dropping_cdr25_moves_its_positions_into_f_mu():
    """82 is the heaviest MHC-contacting framework position in human TRA, and CDR2.5 hid it."""
    with_loop, _ = framework_contact_positions("human", "TRA", "mhc", WITH_CDR25)
    without, _ = framework_contact_positions("human", "TRA", "mhc", CDR12)
    assert 82 in loop_columns(WITH_CDR25) and 82 not in with_loop
    assert 82 not in loop_columns(CDR12) and 82 in without
    assert set(with_loop) < set(without)


@pytest.mark.parametrize("species,locus", STRATA)
def test_f_mu_is_the_dominant_framework_contact_and_peptide_is_not(species, locus):
    """Peptide-facing framework is negligible beside MHC-facing, so there is no third term."""
    import polars as pl

    from vdjmatch.match.contacts import load_atlas

    outside = ~pl.col("imgt_position").is_in(loop_columns(CDR12))
    rows = load_atlas().filter((pl.col("species") == species) & (pl.col("locus") == locus)
                               & (pl.col("structures") >= 10) & outside)
    mhc = rows.filter(pl.col("partner") == "mhc")["contacts"].sum()
    peptide = rows.filter(pl.col("partner") == "peptide")["contacts"].sum()
    assert mhc > 3 * peptide


def test_f_pi_is_pairs_and_f_mu_is_positions():
    """The two regions are not the same object: one is scored jointly across chains."""
    pairs, pair_weights = interface_pairs("human")
    positions, _ = framework_contact_positions("human", "TRB", "mhc", CDR12)
    assert all(isinstance(p, tuple) and len(p) == 2 for p in pairs)
    assert all(isinstance(p, (int, np.integer)) for p in positions)
    assert np.mean(pair_weights) == pytest.approx(1.0)


@pytest.mark.parametrize("species", ["human", "mouse"])
def test_the_region_family_only_ever_adds_and_never_between_equals(species):
    base = precompute_v_loop_distances(species=species, v_regions="cdr12")
    extended = precompute_v_loop_distances(species=species, v_regions="cdr12-fmu")
    for locus in ("TRA", "TRB"):
        alleles_b, d_base = base["tables"][locus]
        alleles_e, d_ext = extended["tables"][locus]
        assert np.array_equal(alleles_b, alleles_e)
        added = d_ext.astype(int) - d_base.astype(int)
        assert added.min() >= 0
        assert added.sum() > 0
        assert np.array_equal(np.diag(added), np.zeros(len(added), dtype=added.dtype))


def test_adding_positions_is_not_reweighting_them():
    """The arm that regressed redistributed the block's mass; this one enlarges the block."""
    base = precompute_v_loop_distances(species="human", v_regions="cdr12")
    reweighted = precompute_v_loop_distances(species="human", contact_partner="mhc")
    extended = precompute_v_loop_distances(species="human", v_regions="cdr12-fmu")
    for locus in ("TRA", "TRB"):
        b = base["tables"][locus][1].sum(dtype=np.float64)
        e = extended["tables"][locus][1].sum(dtype=np.float64)
        full = precompute_v_loop_distances(species="human")["tables"][locus][1]
        r = reweighted["tables"][locus][1].sum(dtype=np.float64)
        assert r == pytest.approx(full.sum(dtype=np.float64), rel=0.02)
        assert e > b * 1.05


def test_bad_inputs_are_refused():
    with pytest.raises(ValueError, match="contact partner must be"):
        framework_contact_positions("human", "TRA", "ligand", CDR12)
    with pytest.raises(ValueError, match="at least one supporting structure"):
        framework_contact_positions("human", "TRA", "mhc", CDR12, min_structures=0)
    with pytest.raises(ValueError, match="supporting structures"):
        framework_contact_positions("human", "TRA", "mhc", CDR12, min_structures=10_000)
    with pytest.raises(ValueError, match="v_regions must be one of"):
        precompute_v_loop_distances(species="human", v_regions="cdr12-fpi")
