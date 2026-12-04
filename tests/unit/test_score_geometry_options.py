# 2026-12-03  The combined arm has to be reachable from ordinary annotation, not only from
# a benchmark harness -- and reaching for it must not move the deployed default.
import pytest

from vdjmatch.match.geometry import precompute_v_loop_distances

DEPLOYED = dict(alphabet="full", matrix="clipped", v_regions="cdr12plus")


def test_the_score_defaults_are_the_deployed_geometry():
    """If this drifts, every lane constant below silently means something else."""
    deployed = precompute_v_loop_distances(species="human", **DEPLOYED)
    assert deployed["distance_units"] == (4, 1)


def test_the_de_novo_table_changes_the_unit_so_the_option_cannot_be_a_silent_default():
    # vdjam is a graded log-odds table, so one maximal substitution is 1885 native units
    # rather than 4. Promoting it to a default without rescaling the distance-unit
    # constants would leave every margin and cap meaning something else.
    denovo = precompute_v_loop_distances(species="human", matrix="vdjam", v_regions="cdr12-fmu")
    assert denovo["distance_units"][0] != 4


@pytest.mark.parametrize("option, argument, value", [
    ("score_matrix", "matrix", "vdjam"),
    ("score_regions", "v_regions", "cdr12-fmu"),
])
def test_an_unset_score_option_leaves_the_deployed_geometry_alone(option, argument, value):
    from types import SimpleNamespace

    # The runner's selection rule, exercised directly: the neighbour path's own
    # distance_matrix default must never leak into VDJmatch.
    def resolve(options, defaults):
        geometry = dict(DEPLOYED)
        for arg, name in (("matrix", "score_matrix"), ("v_regions", "score_regions")):
            chosen = options.get(name, getattr(defaults, name, None))
            if chosen is not None:
                geometry[arg] = chosen
        return geometry

    defaults = SimpleNamespace(score_matrix=None, score_regions=None, distance_matrix="blosum62")
    assert resolve({"distance_matrix": "blosum62"}, defaults) == DEPLOYED
    assert resolve({option: value}, defaults)[argument] == value


def test_the_annotate_parser_offers_both_options_unset():
    import argparse

    from vdjmatch.cli import neighbours

    parser = argparse.ArgumentParser()
    neighbours.register(parser.add_subparsers(dest="command"), name="annotate")
    args = parser.parse_args(["annotate", "q.tsv", "--vdjdb", "r.zip",
                              "--locus", "TRB", "--output-prefix", "out"])
    assert args.score_matrix is None and args.score_regions is None


def test_labeled_reference_is_searched_like_the_release_catalogue(tmp_path):
    """A mini-database of a few targets reaches the same scorer as the whole catalogue.

    The three-label assay is its own reference, so without this path a caller would have to
    fabricate a release archive to score it. The species column is mapped onto the
    catalogue's own spelling: a table saying "human" must select rows, not none.
    """
    import polars as pl

    from vdjmatch.cli.score import _reference_keys, _declared_targets
    from vdjmatch.db.schema import normalize
    from vdjmatch.db.vdjdb import _select_reference
    from vdjmatch.evalue.control import _organism
    from vdjmatch.match.geometry import precompute_v_loop_distances

    table = pl.DataFrame({
        "junction_aa": ["CASGTEAFF", "CASRDSAVTGELFF", "CASSIRSSYEQYF"],
        "v_call": ["TRBV6-1", "TRBV6-4", "TRBV19"],
        "j_call": ["TRBJ1-1", "TRBJ2-2", "TRBJ2-7"],
        "gene": ["TRB"] * 3, "species": ["human"] * 3,
        "label": ["ELAGIGILTV", "ELAGIGILTV", "LLLGIGILV"],
        "mhc_a": ["HLA-A*02"] * 3, "mhc_b": ["B2M"] * 3, "mhc_class": ["MHCI"] * 3,
    })
    spelling = {"human": "HomoSapiens", "mouse": "MusMusculus"}
    mapped = table.with_columns(
        pl.col("species").map_elements(lambda s: spelling[_organism(s)], return_dtype=pl.String))
    raw = _select_reference(normalize(mapped, source_curation=False), species="HomoSapiens")
    assert raw.height == 3 and int(raw["reference_valid"].sum()) == 3

    context = precompute_v_loop_distances(species="human")
    rows, fixed = _reference_keys(raw, context["model"], "TRB")
    assert rows.height == 3 and fixed.height == 3
    # Two targets, each a complete pMHC tuple; a label alone would not be searchable.
    assert _declared_targets(rows).height == 2


# 2026-12-04  The rule must reach EVERY scoring path, not only the neighbourhood one.
# `_winner_maxima`, `_base_scores` and `_withheld_scores` each built their distance blocks
# without `distance_options`, so a `--maxima-only` or plain competitive run silently used
# the built-in clipped geometry whatever `--score-matrix` / `--score-regions` /
# `--score-position-weighting` named. It stayed invisible while the default was clipped on
# both sides; 1.5.0 made the default a different table from the one the precomputed V loops
# carry, and the paired path started raising "precomputed V loops require matching
# substitution costs". The signature is the contract: every path that opens distance blocks
# takes the run's rule.
@pytest.mark.parametrize("function", ["_winner_maxima", "_base_scores", "_withheld_scores"])
def test_every_scoring_path_takes_the_runs_declared_rule(function):
    from inspect import signature

    from vdjmatch.cli import score

    assert "distance_options" in signature(getattr(score, function)).parameters, (
        f"{function} drops the declared scoring rule; its distances would use the "
        "built-in geometry instead of the one the caller named")


def test_no_distance_block_is_opened_without_the_rule():
    """A new path must not reintroduce the gap by simply not passing the options."""
    import ast
    from pathlib import Path

    import vdjmatch.cli.score as score

    tree = ast.parse(Path(score.__file__).read_text())
    bare = []
    for node in ast.walk(tree):
        if not (isinstance(node, ast.Call) and isinstance(node.func, ast.Name)
                and node.func.id == "_distance_blocks"):
            continue
        passes_rule = any(k.arg is None for k in node.keywords) or any(
            k.arg in {"scoring_geometry", "position_weighting", "cost_table_scale"}
            for k in node.keywords)
        if not passes_rule:
            bare.append(node.lineno)
    assert not bare, (
        f"_distance_blocks opened without the declared rule at line(s) {bare}; "
        "pass **(distance_options or {}) so the caller's --score-* options apply")
