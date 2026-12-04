"""The `vdjmatch evalue` verb: the Karlin-Altschul tail, reachable from the CLI.

The manuscript reports the agreement between the control-predicted E-value and the
observed target neighbour count. AGENTS requires every such number to come from the
published CLI rather than from an analysis script calling the Python API, so the verb
exists and these pin what it must not silently change.
"""
import subprocess
import sys

import polars as pl
import pytest


def _run(tmp_path, queries, target, control, *extra):
    tmp_path.mkdir(parents=True, exist_ok=True)

    def write(name, rows, column="junction_aa"):
        path = tmp_path / name
        path.write_text(f"{column}\n" + "".join(f"{r}\n" for r in rows))
        return path

    out = tmp_path / "e.tsv"
    run = subprocess.run(
        [sys.executable, "-m", "vdjmatch.cli.__main__", "evalue",
         str(write("q.tsv", queries)), "--target", str(write("t.tsv", target)),
         "--control", str(write("c.tsv", control)), "--output", str(out), *extra],
        capture_output=True, text=True, timeout=120)
    return run, out


BASE = ["CASSLGGEEGYTF", "CASSPDRGQETQYF", "CASSFSTCSANYGYTF", "CASRGQGAGELFF"]


def test_one_row_per_input_query_in_input_order(tmp_path):
    """Queries are the caller's rows, not a key set.

    `query_evalues` documents one row per input in input order. Deduplicating them
    silently returns a different table from the one asked for -- only the *reference*
    populations collapse to distinct keys, because N and M are key counts.
    """
    queries = ["CASSLGGEEGYTF", "CASSLGGEEGYTF", "CASRGQGAGELFF"]
    run, out = _run(tmp_path, queries, BASE, BASE + ["CASSQETQYF", "CASSLAPGATNEKLFF"])
    assert run.returncode == 0, run.stderr
    table = pl.read_csv(out, separator="\t")
    assert table["query_cdr3"].to_list() == queries
    assert "20,000" not in run.stdout and "3 queries" in run.stdout


def test_reference_populations_are_distinct_keys(tmp_path):
    """N and M count distinct junctions, so a repeated reference row is one key."""
    run_plain, _ = _run(tmp_path / "a", BASE[:2], BASE, BASE)
    run_dup, _ = _run(tmp_path / "b", BASE[:2], BASE + BASE, BASE + BASE + BASE)
    for run in (run_plain, run_dup):
        assert run.returncode == 0, run.stderr
    def counts(stdout):
        line = [l for l in stdout.splitlines() if "target keys" in l][0]
        return line.split("N=")[1].split(" ")[0], line.split("M=")[1].split(" ")[0]
    assert counts(run_plain.stdout) == counts(run_dup.stdout)


def test_agreement_covers_every_query_not_only_supported_ones(tmp_path):
    """A query with no hit that the background predicted few for is the claim holding.

    Restricting the correlation to queries with a hit keeps only the cases the formalism
    finds easiest and reports a number about a population the caller never asked for.
    """
    queries = BASE + ["WWWWWWWWWWW", "YYYYYYYYYYY"]
    run, out = _run(tmp_path, queries, BASE, BASE + ["CASSQETQYF"])
    assert run.returncode == 0, run.stderr
    table = pl.read_csv(out, separator="\t")
    assert table.height == len(queries)
    # the two nonsense queries have neither target nor control neighbours
    assert table.filter(pl.col("query_cdr3").str.starts_with("W"))["n_target"].item() == 0


def test_missing_column_names_the_columns_present(tmp_path):
    run, _ = _run(tmp_path, BASE, BASE, BASE, "--junction-col", "cdr3_aa")
    assert run.returncode != 0
    assert "cdr3_aa absent" in run.stderr and "junction_aa" in run.stderr


@pytest.mark.parametrize("radius", [1, 2])
def test_radius_is_built_by_the_owning_builder(tmp_path, radius):
    """A hand-rolled SearchParams leaves the per-operation edit limits at zero and
    returns no hits at any penalty; `match.scope.graded_search_params` owns it."""
    run, out = _run(tmp_path / str(radius), BASE, BASE, BASE, "--radius", str(radius))
    assert run.returncode == 0, run.stderr
    table = pl.read_csv(out, separator="\t")
    assert table["n_target"].sum() > 0
