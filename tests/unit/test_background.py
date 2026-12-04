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
