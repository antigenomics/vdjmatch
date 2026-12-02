"""Precursor-frequency estimators.

The maths tests are regressions against an independent oracle, not golden numbers: the closed-form
ball is checked against brute-force enumeration of the same ball, and the exact union against
enumerating the union. Both oracles are slow and correct; the fast paths are what ships.
"""
import math

import pytest

from vdjmatch.precursor import (
    RecombinationEvent,
    ball_mass,
    check_junctions,
    closed_ball_mass,
    coverage_corrected_mass,
    event_ratio,
    expected_cells,
    load_model,
    motif_mass,
    observed_mass,
    p_at_least,
    paired_frequency,
    pgen,
    precursor_frequency,
    shell_profile,
    union_mass,
    unseen_junctions,
)

vdjtools = pytest.importorskip("vdjtools", reason="needs the optional vdjmatch[precursor] extra")

A = "CASSLAPGATNEKLFF"
B = "CASSLAPGATNEKLYF"      # Hamming-1 from A -> balls share 20 sequences
C = "CASSLAPGATNEKQYF"      # Hamming-2 from A -> balls share 2 sequences
FAR = "CASSQDRDTQYF"        # different length -> balls cannot overlap at any radius


@pytest.fixture(scope="module")
def model():
    return load_model("TRB")


# --------------------------------------------------------------------------- no model needed
def test_check_junctions_splits_on_the_conserved_anchors():
    ok, bad = check_junctions([A, "ASSLAPGATNEKL", B, "CASSLAPGATNEKLW"])
    assert ok == [A, B, "CASSLAPGATNEKLW"]
    assert bad == ["ASSLAPGATNEKL"]          # anchor-stripped IMGT CDR3 would score 0.0 silently


@pytest.mark.parametrize("bad,why", [
    (dict(donor="", v="V", j="J", junction_nt="ACG" * 3, junction_aa="CAF"), "pooled donor"),
    (dict(donor="d", v="V", j="J", junction_nt="CAF", junction_aa="CAF"), "aa as the nt key"),
    (dict(donor="d", v="V", j="J", junction_nt="ACG" * 2, junction_aa="CAF"), "length mismatch"),
])
def test_recombination_event_rejects_the_silent_mistakes(bad, why):
    with pytest.raises(ValueError):
        RecombinationEvent(**bad)


def test_p_at_least_matches_poisson_and_is_monotone_in_k():
    f, n = 1e-6, 1e7                          # lambda = 10
    assert p_at_least(f, n, 1) == pytest.approx(1 - math.exp(-10.0))
    assert p_at_least(f, n, 1) > p_at_least(f, n, 10) > p_at_least(f, n, 30)
    assert p_at_least(0.0, n, 1) == 0.0
    with pytest.raises(ValueError):
        p_at_least(f, n, 0)


def test_expected_cells_and_pairing_are_plain_products():
    assert expected_cells(1e-6, n_cells=1e11, compartment=0.3) == pytest.approx(3e4)
    assert paired_frequency(1e-3, 1e-3, kappa=0.5) == pytest.approx(5e-7)


# --------------------------------------------------------------------------- the closed ball
def test_closed_ball_r1_reproduces_the_native_hamming_1_mass(model):
    fast = closed_ball_mass(model, [A, B, C], r=1)
    native = pgen(model, [A, B, C], mismatches=1)
    for f, n in zip(fast, native):
        assert f == pytest.approx(n, rel=1e-12)


@pytest.mark.parametrize("r", [0, 1, 2])
def test_closed_ball_matches_brute_force_enumeration(model, r):
    from seqtree.distance import neighbourhood
    brute = sum(pgen(model, neighbourhood(A, r=r)))
    assert closed_ball_mass(model, [A], r=r)[0] == pytest.approx(brute, rel=1e-9)


def test_closed_ball_rejects_a_radius_past_the_sequence(model):
    with pytest.raises(ValueError):
        closed_ball_mass(model, ["CASF"], r=9)


# --------------------------------------------------------------------------- the union
@pytest.mark.parametrize("seqs", [[A, B], [A, C], [A, FAR], [A, B, C], [A, B, C, FAR]])
@pytest.mark.parametrize("r", [1, 2])
def test_union_mass_equals_the_enumerated_union(model, seqs, r):
    fast = union_mass(model, seqs, r=r)
    oracle = ball_mass(model, seqs, r=r)
    assert fast["union"] == pytest.approx(oracle["union"], rel=1e-9)
    assert fast["naive_sum"] == pytest.approx(oracle["naive_sum"], rel=1e-12)


def test_union_is_bounded_by_the_naive_sum_and_exceeds_the_observed_mass(model):
    u = union_mass(model, [A, B], r=1)
    assert observed_mass(model, [A, B]) < u["union"] < u["naive_sum"]
    assert u["overlap"] > 0
    assert u["n_multiply_covered"] == 20          # two centres at Hamming 1 share exactly 20


def test_disjoint_balls_have_nothing_to_correct(model):
    u = union_mass(model, [A, FAR], r=1)          # different lengths, substitutions only
    assert u["overlap"] == pytest.approx(0.0, abs=1e-12)
    assert u["n_multiply_covered"] == 0
    assert u["n_clustered"] == 0


def test_a_single_centre_union_is_its_closed_ball(model):
    u = union_mass(model, [A], r=1)
    assert u["union"] == pytest.approx(closed_ball_mass(model, [A], r=1)[0], rel=1e-12)
    assert u["overlap"] == 0.0


def test_union_of_an_empty_set_is_zero(model):
    assert union_mass(model, [], r=1)["union"] == 0.0
    assert union_mass(model, ["", None], r=1)["n_seqs"] == 0


def test_a_component_above_the_ceiling_raises_rather_than_thrashing(model):
    with pytest.raises(MemoryError, match="connected component"):
        union_mass(model, [A, B], r=2, max_members=10)


# --------------------------------------------------------------------------- shells
def test_shells_partition_the_union_and_retention_interpolates(model):
    prof = shell_profile(model, [A, B], r=2)
    assert sum(s["mass"] for s in prof["shells"]) == pytest.approx(prof["union"], rel=1e-9)
    assert all(s["mass"] >= 0 for s in prof["shells"])
    assert observed_mass(model, [A, B]) < prof["retained"] < prof["union"]
    assert prof["shells"][0]["mass"] == pytest.approx(observed_mass(model, [A, B]), rel=1e-9)


def test_alpha_1_is_the_raw_union_and_alpha_0_is_the_observed_bound(model):
    assert shell_profile(model, [A, B], r=1, alpha=1.0)["retained"] == pytest.approx(
        shell_profile(model, [A, B], r=1)["union"], rel=1e-12)
    assert shell_profile(model, [A, B], r=1, alpha=0.0)["retained"] == pytest.approx(
        observed_mass(model, [A, B]), rel=1e-9)


# --------------------------------------------------------------------------- motifs
def test_a_fully_pinned_motif_is_one_sequence_and_widening_only_adds_mass(model):
    assert motif_mass(model, list(A)) == pytest.approx(observed_mass(model, [A]), rel=1e-12)
    wide = list(A)
    wide[5] = ""
    assert motif_mass(model, wide) > motif_mass(model, list(A))


# --------------------------------------------------------------------------- events
def test_event_ratio_counts_donors_as_distinct_objects():
    nt = "TGT" * len(A)
    events = [RecombinationEvent("d1", "TRBV1", "TRBJ1", nt, A),
              RecombinationEvent("d2", "TRBV1", "TRBJ1", nt, A),   # converged: still two events
              RecombinationEvent("d1", "TRBV1", "TRBJ1", nt, A),   # same key: one event
              RecombinationEvent("d3", "TRBV1", "TRBJ1", "ACG" * len(FAR), FAR)]
    out = event_ratio([A], events, r=0)
    assert out["denominator"] == 3
    assert out["matched"] == 2


def test_event_ratio_radius_1_is_a_superset_of_exact_matching():
    nt = "TGT" * len(B)
    events = [RecombinationEvent("d1", "TRBV1", "TRBJ1", nt, B)]
    assert event_ratio([A], events, r=0)["matched"] == 0
    assert event_ratio([A], events, r=1)["matched"] == 1


def test_event_ratio_prevalence_counts_donors_not_events():
    """Prevalence is the readout an enrichment study reports, and it is not the pooled ratio.

    d1 contributes two matching events and d2 one, so the pooled `f_hat` weights d1 twice while
    prevalence counts each donor once -- 3 of 4 events match, but 2 of 3 donors do.
    """
    nt_a, nt_b = "TGT" * len(A), "TGC" * len(A)
    events = [RecombinationEvent("d1", "TRBV1", "TRBJ1", nt_a, A),
              RecombinationEvent("d1", "TRBV2", "TRBJ1", nt_b, A),   # same donor, second event
              RecombinationEvent("d2", "TRBV1", "TRBJ1", nt_a, A),
              RecombinationEvent("d3", "TRBV1", "TRBJ1", "ACG" * len(FAR), FAR)]
    out = event_ratio([A], events, r=0)
    assert out["denominator"] == 4
    assert out["matched"] == 3
    assert out["n_donors"] == 3
    assert out["n_donors_hit"] == 2
    assert out["prevalence"] == pytest.approx(2 / 3)
    assert out["f_hat"] == pytest.approx(3 / 4)


def test_event_ratio_per_donor_uses_each_donor_own_denominator():
    """A donor's `f_hat` divides by that donor's events, not by the pooled total.

    d1 is sequenced twice as deep as d2 and matches once in each: pooling would call them equal,
    per-donor calls d2 twice the rate. That difference is the whole point of the spread.
    """
    nt_a, nt_b = "TGT" * len(A), "TGC" * len(A)
    events = [RecombinationEvent("d1", "TRBV1", "TRBJ1", nt_a, A),
              RecombinationEvent("d1", "TRBV2", "TRBJ1", "ACG" * len(FAR), FAR),
              RecombinationEvent("d2", "TRBV1", "TRBJ1", nt_b, A)]
    out = event_ratio([A], events, r=0, per_donor=True)
    assert out["donors"]["d1"] == {"matched": 1, "events": 2, "f_hat": pytest.approx(0.5)}
    assert out["donors"]["d2"] == {"matched": 1, "events": 1, "f_hat": pytest.approx(1.0)}
    assert out["f_hat"] == pytest.approx(2 / 3)          # pooled: a ratio of sums, not a mean
    assert "donors" not in event_ratio([A], events, r=0)["epitopes"][""]


def test_event_ratio_shares_one_denominator_across_epitopes():
    nt = "TGT" * len(A)
    events = [RecombinationEvent("d1", "TRBV1", "TRBJ1", nt, A)]
    out = event_ratio({"e1": [A], "e2": [FAR]}, events, r=0)
    assert out["epitopes"]["e1"]["matched"] == 1
    assert out["epitopes"]["e2"]["matched"] == 0
    assert out["denominator"] == 1


# --------------------------------------------------------------------------- unseen
def test_coverage_correction_degenerates_loudly_on_all_singletons(model):
    out = coverage_corrected_mass(model, [A, B, C], [1, 1, 1], n_units=3)
    assert out["degenerate"] and "singleton" in out["reason"]
    assert out["corrected"] == out["observed"]        # the bound, not an infinity


def test_coverage_correction_needs_two_capture_units(model):
    out = coverage_corrected_mass(model, [A, B], [1, 1], n_units=1)
    assert out["degenerate"] and "capture units" in out["reason"]


def test_coverage_correction_rejects_impossible_multiplicities(model):
    with pytest.raises(ValueError):
        coverage_corrected_mass(model, [A, B], [0, 1], n_units=2)
    with pytest.raises(ValueError):
        coverage_corrected_mass(model, [A, B], [5, 1], n_units=2)
    with pytest.raises(ValueError):
        coverage_corrected_mass(model, [A, B], [1], n_units=2)


def test_unseen_junctions_reports_richness_alongside_mass(model):
    seqs = [A, B, C, FAR, "CASSLAPGATNEKLWF", "CASSPAPGATNEKLFF"]
    out = unseen_junctions(model, seqs, [4, 3, 2, 1, 1, 1], n_units=5)
    # Not a skip: this toy set is fixed, so a degenerate capture curve is the
    # computation under test going wrong, not a property of the inputs.
    assert not out["degenerate"], out["reason"]
    assert out["n_total"] >= out["n_observed"]
    assert out["n_unseen"] == pytest.approx(out["n_total"] - out["n_observed"], rel=1e-9)
    assert out["unseen_mass"] >= 0
    # the whole point: unseen members are the rare ones, so they are individually smaller
    assert out["rarity_ratio"] is None or out["rarity_ratio"] > 1.0


# --------------------------------------------------------------------------- the bridge
def test_precursor_frequency_is_linear_in_q_and_carries_its_calibration(model):
    raw = precursor_frequency(model, [A, B], r=1)
    cal = precursor_frequency(model, [A, B], r=1, q=9.41)
    assert raw["q"] == 1.0 and cal["q"] == 9.41
    assert cal["F"] == pytest.approx(9.41 * raw["F"], rel=1e-12)
    assert raw["F"] == pytest.approx(raw["retained"], rel=1e-12)


def test_precursor_frequency_omits_poisson_fields_without_n_eff(model):
    assert precursor_frequency(model, [A], r=1)["lambda"] is None
    out = precursor_frequency(model, [A], r=1, n_eff=1e8)
    assert out["lambda"] == pytest.approx(1e8 * out["F"], rel=1e-12)
    assert 0.0 <= out["p_ge_10"] <= out["p_ge_1"] <= 1.0


def test_occupancy_saturates_in_depth_and_splits_seen_from_unseen(model):
    from vdjmatch.precursor import occupancy

    seqs = [A, B, C, FAR]
    o = occupancy(model, seqs, r=1, n_eff=1e8)
    assert o["S"] > len(seqs)                       # the ball is bigger than the observed set
    assert 0 < o["n_seen"] < o["S"]
    assert o["n_unseen"] == pytest.approx(o["S"] - o["n_seen"], rel=1e-9)
    assert o["seen_fraction"] == pytest.approx(o["n_seen"] / o["S"], rel=1e-9)
    # deeper sampling can only reveal more, and it saturates at S rather than growing past it
    deep = occupancy(model, seqs, r=1, n_eff=1e14)
    assert deep["n_seen"] > o["n_seen"]
    assert deep["n_seen"] <= deep["S"] * (1 + 1e-9)
    assert occupancy(model, seqs, r=1)["n_seen"] is None    # no depth given, no count claimed


def test_occupancy_S_is_the_cognacy_weighted_ball_size(model):
    from seqtree.distance import union_size

    from vdjmatch.precursor import occupancy

    seqs = [A, FAR]                                  # disjoint balls, so shells are unambiguous
    o = occupancy(model, seqs, r=1, alpha=1.0)
    assert o["S"] == pytest.approx(union_size(seqs, r=1), rel=1e-12)
    # alpha down-weights the outer shell, so S falls between the observed count and the full ball
    o_a = occupancy(model, seqs, r=1, alpha=0.1)
    assert len(seqs) < o_a["S"] < o["S"]


def test_union_counts_its_members_and_skips_the_count_when_asked(model):
    u = union_mass(model, [A, B], r=1)
    assert u["n_union"] == ball_mass(model, [A, B], r=1)["n_union"]
    assert u["n_union"] > 2                       # the uncatalogued candidates are the rest
    assert union_mass(model, [A, B], r=1, count_members=False)["n_union"] is None


# --------------------------------------------------------------------------- the report / CLI
def test_report_row_carries_the_spread_and_the_finite_ball_census(model):
    from vdjmatch.precursor import summarise_group
    row = summarise_group(model, [A, B, C, FAR, "ASSLAPGATNEKL"], group="e", chain="TRB")
    assert row["n_records"] == 5 and row["n_junctions"] == 4 and row["n_dropped"] == 1
    assert row["pgen_log10_span"] > 0 and 0 < row["top1_share"] <= row["top10_share"] <= 1.0
    assert row["n_unseen_ball"] == row["n_ball"] - row["n_junctions"]
    assert row["unseen_ball_mass"] == pytest.approx(row["union"] - row["observed_mass"], rel=1e-9)
    assert row["unseen_status"] == "no capture units given"


def test_cli_precursor_writes_one_row_per_group(tmp_path, model):
    import polars as pl

    from vdjmatch.cli.__main__ import main

    src = tmp_path / "tcrs.tsv"
    pl.DataFrame({"cdr3": [A, B, FAR, C], "epitope": ["e1", "e1", "e2", "e2"],
                  "ref": ["s1", "s2", "s1", "s1"]}).write_csv(src, separator="\t")
    out = tmp_path / "out.txt"
    assert main(["precursor", str(src), "--group-by", "epitope", "--capture-col", "ref",
                 "--q", "9.41", "-o", str(out)]) == 0
    got = pl.read_csv(out, separator="\t")
    assert got.height == 2
    assert set(got["group"]) == {"e1", "e2"}
    assert (got["q"] == 9.41).all()
    assert (got["F"] > 0).all()


def test_cli_precursor_refuses_species_organism_mismatch():
    """Mouse VDJdb against the human model scores fine and is wrong; it has to be refused.

    Every group returns a finite `F` -- a median 0.157x of the right answer with an 11x spread
    across epitopes -- so the ranking is corrupted too, and nothing in the output says so.
    """
    from vdjmatch.cli.__main__ import main

    with pytest.raises(SystemExit) as e:
        main(["precursor", "--vdjdb", "--species", "MusMusculus", "-o", "/dev/null"])
    assert "--organism mouse" in str(e.value)


def test_cli_precursor_switches_source_for_non_human_organism():
    """`olga` has no mouse model, so --organism mouse must move to `arda` rather than fail.

    The switch is the first thing the command does, so a deliberately thin namespace is enough:
    it runs far enough to flip `source`, then trips on the first thing it actually needs. That is
    the assertion -- we are testing the switch, not the rest of the command.

    It reads a *sample file* rather than VDJdb so the test stays hermetic: the `--vdjdb` path
    downloads the database, which made this fail with a `URLError` on a machine with no network
    instead of exercising the switch.
    """
    import argparse

    from vdjmatch.cli.__main__ import _cmd_precursor

    a = argparse.Namespace(organism="mouse", source="olga", species="MusMusculus",
                           vdjdb=False, samples=["does-not-exist.tsv"], table=None, pin=None,
                           mhc_class=None)
    with pytest.raises(Exception):
        _cmd_precursor(a)
    assert a.source == "arda"


# --- the published-measurement loaders -------------------------------------------------------
#
# These read a TSV; the network path is `hf_hub_download`, which the `source=` argument bypasses.
# Everything worth testing is the filtering, so the fixtures are written to tmp_path and no test
# here touches HuggingFace.

_COMP_HEADER = ("study\tpmid\tdoi\tsource_type\tspecies\tsubset\tmhc_class\tmhc_allele\t"
                "epitope_name\tepitope_seq\tseq_provenance\tcohort\tnaive\tassay\tdesign\tstat\t"
                "n_donors\tdonor_id\tfreq_per_1e6_naive\tfreq_per_1e6_published\tdenominator\t"
                "cells_per_animal\tas_published\textraction\tnotes\tlab")


def _comp_row(study, seq, freq, *, source_type="primary", design="measured", naive="1",
              species="human", lab=None, notes=""):
    f = {"study": study, "source_type": source_type, "species": species, "epitope_seq": seq,
         "naive": naive, "design": design, "freq_per_1e6_naive": freq, "notes": notes,
         "lab": lab or study}
    cols = _COMP_HEADER.split("\t")
    return "\t".join(str(f.get(c, "")) for c in cols)


def _write_comp(tmp_path, rows):
    p = tmp_path / "comp.tsv"
    p.write_text(_COMP_HEADER + "\n" + "\n".join(rows) + "\n")
    return p


def test_load_compendium_measured_only_drops_set_and_memory(tmp_path):
    """`design=set` is a frequency the experimenter imposed, `naive=0` is a memory arm.

    Neither is a measurement of the endogenous naive repertoire, which is what `F(e)` estimates, so
    the default must not silently validate against them.
    """
    from vdjmatch.precursor import load_compendium

    p = _write_comp(tmp_path, [
        _comp_row("Real 2020", "SIINFEKL", 8.0),
        _comp_row("Titrated 2021", "SIINFEKL", 500.0, design="set"),
        _comp_row("Memory 2022", "SIINFEKL", 900.0, naive="0"),
    ])
    kept = load_compendium(p)
    assert kept["study"].to_list() == ["Real 2020"]
    assert load_compendium(p, measured_only=False).height == 3


def test_load_compendium_dedup_drops_only_the_restated_primary(tmp_path):
    """A review row restating a primary we already hold is one measurement, not two.

    The review row for a lab we do *not* hold as a primary is independent and must survive.
    """
    from vdjmatch.precursor import load_compendium

    p = _write_comp(tmp_path, [
        _comp_row("Obar 2008", "SIINFEKL", 6.5, species="mouse"),
        _comp_row("Jenkins 2012", "SIINFEKL", 8.0, species="mouse", source_type="review",
                  lab="Obar 2008", notes="Table 1; primary: Obar 2008"),
        _comp_row("Jenkins 2012", "SIINFEKL", 10.0, species="mouse", source_type="review",
                  lab="Flesch 2010", notes="Table 1; primary: Flesch 2010"),
    ])
    assert load_compendium(p).height == 3
    kept = load_compendium(p, dedup_retabulations=True)
    assert sorted(kept["lab"].to_list()) == ["Flesch 2010", "Obar 2008"]


def test_load_compendium_species_filter(tmp_path):
    from vdjmatch.precursor import load_compendium

    p = _write_comp(tmp_path, [_comp_row("A", "SIINFEKL", 8.0, species="mouse"),
                               _comp_row("B", "GILGFVFTL", 134.0, species="human")])
    assert load_compendium(p, species="human")["study"].to_list() == ["B"]


def test_load_estimates_pins_numeric_columns_blank_in_every_row(tmp_path):
    """A column blank for a whole arm must still arrive numeric.

    `event_ratio` exists only where a pooled control repertoire does, so it is empty for every human
    row. Left to inference it becomes a string and arithmetic fails at the call site rather than
    here.
    """
    import polars as pl

    from vdjmatch.precursor import load_estimates

    p = tmp_path / "est.tsv"
    p.write_text("species\tsource\tchain\tepitope_seq\tn_junctions\tunion\tevent_ratio\n"
                 "human\tarda\tTRB\tGILGFVFTL\t6627\t0.000882\t\n"
                 "human\tarda\tTRB\tNLVPMVATV\t13338\t0.00157\t\n")
    est = load_estimates(p)
    assert est["event_ratio"].dtype == pl.Float64
    assert est["union"].dtype == pl.Float64
    assert (est["union"] * 1e6).to_list() == pytest.approx([882.0, 1570.0], rel=1e-6)
