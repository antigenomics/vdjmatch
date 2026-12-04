"""The declared null background: redrawable from its receipt, and structureless. 2026-12-04.

The open-set gate reads a false-call rate off this population, so what has to be pinned is
not the sequences but the two properties the rate depends on: that the seed reproduces the
draw exactly, and that the paired background carries no pairing.
"""
import json
import subprocess
import sys

import polars as pl
import pytest

from vdjmatch.cli.__main__ import main


def _draw(tmp_path, name, *args):
    out = tmp_path / name
    assert main(["background", "--output-dir", str(out), *args]) == 0
    return (pl.read_csv(out / "queries.tsv", separator="\t"),
            json.loads((out / "manifest.json").read_text()))


def test_the_seed_reproduces_the_draw_and_a_different_seed_does_not(tmp_path):
    first, manifest = _draw(tmp_path, "a", "--locus", "TRB", "-n", "200", "--seed", "11")
    again, repeat = _draw(tmp_path, "b", "--locus", "TRB", "-n", "200", "--seed", "11")
    other, _ = _draw(tmp_path, "c", "--locus", "TRB", "-n", "200", "--seed", "12")
    assert first.equals(again)
    assert manifest["queries_sha256"] == repeat["queries_sha256"]
    assert not first["junction_aa"].equals(other["junction_aa"])


def test_every_drawn_junction_is_a_productive_rearrangement(tmp_path):
    drawn, manifest = _draw(tmp_path, "p", "--locus", "TRA", "-n", "300", "--seed", "3")
    assert manifest["productive_only"] is True
    junctions = drawn["junction_aa"]
    assert junctions.str.contains(r"\*").sum() == 0
    assert junctions.str.len_chars().min() >= 5
    assert drawn["v_call"].str.starts_with("TRAV").all()
    assert (drawn["locus"] == "TRA").all() and (drawn["species"] == "human").all()


def test_the_paired_background_pairs_independent_chains(tmp_path):
    """Alpha is the same draw whether or not beta is taken beside it, which is what makes
    the pairing random rather than modelled."""
    paired, manifest = _draw(tmp_path, "ab", "--locus", "paired", "-n", "150", "--seed", "5")
    alpha, _ = _draw(tmp_path, "a1", "--locus", "TRA", "-n", "150", "--seed", "5")
    assert manifest["pairing"] == "independent per-chain draws paired at random"
    assert manifest["sampling_unit"] == "paired receptor"
    assert manifest["queries"] == 150 and manifest["rows"] == 300
    drawn_alpha = paired.filter(pl.col("locus") == "TRA")
    assert drawn_alpha["junction_aa"].to_list() == alpha["junction_aa"].to_list()
    # The two chains come off different streams, so neither follows the other.
    assert not drawn_alpha["junction_aa"].equals(paired.filter(pl.col("locus") == "TRB")["junction_aa"])
    assert paired["pair_id"].n_unique() == 150


def test_mouse_and_human_draw_from_different_models(tmp_path):
    _, human = _draw(tmp_path, "h", "--species", "human", "--locus", "TRB", "-n", "20", "--seed", "1")
    _, mouse = _draw(tmp_path, "m", "--species", "mouse", "--locus", "TRB", "-n", "20", "--seed", "1")
    assert human["models"]["TRB"]["sha256"] != mouse["models"]["TRB"]["sha256"]
    assert human["models"]["TRB"]["organism"] == "human"
    assert mouse["models"]["TRB"]["organism"] == "mouse"


def test_the_seed_has_no_default(tmp_path):
    """An unpinned background cannot be redrawn, so the verb refuses to invent one."""
    done = subprocess.run([sys.executable, "-m", "vdjmatch.cli", "background", "--locus", "TRB",
                           "-n", "5", "--output-dir", str(tmp_path / "x")],
                          capture_output=True, text=True, timeout=120)
    assert done.returncode != 0
    assert "--seed" in done.stderr


def test_an_empty_background_is_refused(tmp_path):
    with pytest.raises(SystemExit):
        _draw(tmp_path, "z", "--locus", "TRB", "-n", "0", "--seed", "1")


def _control(tmp_path, name, junctions, genes, locus="TRB"):
    """A control repertoire in the vdjtools layout the ISALGO AIRR Control files use."""
    path = tmp_path / name
    pl.DataFrame({
        "count": [10] * len(junctions), "freq": [0.1] * len(junctions),
        "cdr3nt": ["TGT" * len(j) for j in junctions], "cdr3aa": junctions,
        "v": genes, "d": [""] * len(junctions),
        "j": [f"{locus}J1-1"] * len(junctions),
    }).write_csv(path, separator="\t")
    return path


BETA = ["CASSLAPGATNEKLFF", "CASSQDRGQETQYF", "CSARDRTGNGYTF", "CASSFSTCSANYGYTF",
        "CASRGQGAGELFF", "CASSPDRGQETQYF"]
ALPHA = ["CAVNRDDKIIF", "CAVSGGSNYKLTF", "CAGPGSNTGKLIF", "CAMRTRNAGNMLTF"]


def test_a_declared_control_is_read_through_the_owning_normaliser(tmp_path):
    path = _control(tmp_path, "c.tsv", BETA, ["TRBV7-9"] * len(BETA))
    drawn, manifest = _draw(tmp_path, "c", "--locus", "TRB", "--seed", "7",
                            "--from-control", str(path))
    assert manifest["source"] == "control"
    assert manifest["sampler"] is None and manifest["productive_only"] is None
    receipt = manifest["models"]["TRB"]
    assert receipt["reader"] == "evalue.mock_reference.control_events"
    assert receipt["rows"] == len(BETA) and receipt["seed"] is None
    assert len(receipt["sha256"]) == 64
    # Read abundance is not carried: every row counts once, whatever its count column says.
    assert drawn.height == len(BETA)
    assert set(drawn["junction_aa"]) == set(BETA)


def test_subsampling_a_control_is_reproducible_and_records_its_seed(tmp_path):
    path = _control(tmp_path, "c.tsv", BETA, ["TRBV7-9"] * len(BETA))
    first, manifest = _draw(tmp_path, "s1", "--locus", "TRB", "--seed", "7", "-n", "3",
                            "--from-control", str(path))
    again, _ = _draw(tmp_path, "s2", "--locus", "TRB", "--seed", "7", "-n", "3",
                     "--from-control", str(path))
    other, _ = _draw(tmp_path, "s3", "--locus", "TRB", "--seed", "8", "-n", "3",
                     "--from-control", str(path))
    assert first.height == 3 and manifest["models"]["TRB"]["seed"] == 7
    assert first["junction_aa"].to_list() == again["junction_aa"].to_list()
    assert first["junction_aa"].to_list() != other["junction_aa"].to_list()


def test_a_paired_control_takes_one_repertoire_per_chain(tmp_path):
    alpha = _control(tmp_path, "a.tsv", ALPHA, ["TRAV12-2"] * len(ALPHA), locus="TRA")
    beta = _control(tmp_path, "b.tsv", BETA, ["TRBV7-9"] * len(BETA))
    drawn, manifest = _draw(tmp_path, "ab", "--locus", "paired", "--seed", "7",
                            "--from-control", str(alpha), "--from-control", str(beta))
    # The chains were never observed together, so the pairing is the row order and
    # nothing else, and it reaches only as far as the shorter repertoire.
    assert manifest["pairing"] == "independent per-chain draws paired at random"
    assert manifest["queries"] == len(ALPHA) and manifest["rows"] == 2 * len(ALPHA)
    assert set(manifest["models"]) == {"TRA", "TRB"}
    assert drawn["pair_id"].n_unique() == len(ALPHA)


def test_the_number_of_controls_must_match_the_number_of_chains(tmp_path):
    beta = _control(tmp_path, "b.tsv", BETA, ["TRBV7-9"] * len(BETA))
    with pytest.raises(SystemExit):
        _draw(tmp_path, "bad", "--locus", "paired", "--seed", "7",
              "--from-control", str(beta))


def test_a_generated_background_must_say_how_many(tmp_path):
    with pytest.raises(SystemExit):
        _draw(tmp_path, "nosize", "--locus", "TRB", "--seed", "7")
