"""Exercise the CLI scoring options against the production geometry."""

import pytest

from vdjmatch.match.geometry import precompute_v_loop_distances


@pytest.mark.parametrize("flags,regions,weighting", [
    ([], "cdr12-fmu", "auto"),
    (["--score-regions", "cdr12"], "cdr12", "auto"),
    (["--score-position-weighting", "uniform"], "cdr12-fmu", "uniform"),
])
def test_annotation_geometry_options(flags, regions, weighting):
    from vdjmatch.cli.__main__ import build_parser
    from vdjmatch.runner.scoring import resolve_scoring_rule

    args = build_parser().parse_args(["annotate", "q.tsv", "--vdjdb", "r.zip",
                                     "--locus", "TRB", "-o", "out", *flags])
    assert args.score_matrix is None
    if not flags:
        assert args.score_regions is args.score_position_weighting is None
    context, options, matrix, _ = resolve_scoring_rule(
        species="human", locus=args.locus, chains="b", matrix=args.score_matrix,
        regions=args.score_regions, weighting=args.score_position_weighting)
    assert (matrix, context["v_regions"], options["position_weighting"]) == ("vdjam", regions, weighting)
    assert "TRB" in context["junction_priors"]


def test_a_comparator_table_changes_the_native_integer_unit():
    deployed = precompute_v_loop_distances(species="human", matrix="vdjam", v_regions="cdr12-fmu")
    comparator = precompute_v_loop_distances(species="human", matrix="blosum62", v_regions="cdr12-fmu")
    assert deployed["distance_units"] == (1453, 1)
    assert comparator["distance_units"][0] != deployed["distance_units"][0]


def test_labeled_reference_is_searched_like_the_release_catalogue(tmp_path):
    """A mini-database of a few targets reaches the same scorer as the whole catalogue.

    The three-label assay is its own reference, so without this path a caller would have to
    fabricate a release archive to score it. The species column is mapped onto the
    catalogue's own spelling: a table saying "human" must select rows, not none.
    """
    import polars as pl

    from vdjmatch.runner.scoring import _reference_keys, _declared_targets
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
# The competitive route's three entry points each built their distance blocks without
# `distance_options`, so a run silently used the built-in geometry whatever
# `--score-matrix` / `--score-regions` / `--score-position-weighting` named. That route is
# gone, but the contract it broke is the reason this test exists: the signature is the
# contract, and every path that opens distance blocks takes the run's rule.
# `_distance_blocks` is the primitive the rule is expanded into, so it takes the options
# as its own keywords rather than as one mapping; everything above it carries the mapping.
@pytest.mark.parametrize("function", ["_neighborhood_blocks", "_paired_neighborhood_blocks",
                                      "_background_distances"])
def test_every_scoring_path_takes_the_runs_declared_rule(function):
    from inspect import signature

    from vdjmatch.runner import scoring as score

    assert "distance_options" in signature(getattr(score, function)).parameters, (
        f"{function} drops the declared scoring rule; its distances would use the "
        "built-in geometry instead of the one the caller named")


def test_no_distance_block_is_opened_without_the_rule():
    """A new path must not reintroduce the gap by simply not passing the options."""
    import ast
    from pathlib import Path

    import vdjmatch.runner.scoring as score

    tree = ast.parse(Path(score.__file__).read_text())
    bare = []
    calls = []
    for node in ast.walk(tree):
        if not (isinstance(node, ast.Call) and isinstance(node.func, ast.Name)
                and node.func.id in {"_distance_blocks", "distance_blocks"}):
            continue
        calls.append(node.lineno)
        passes_rule = any(k.arg is None for k in node.keywords) or any(
            k.arg in {"scoring_geometry", "position_weighting", "cost_table_scale"}
            for k in node.keywords)
        if not passes_rule:
            bare.append(node.lineno)
    assert calls, "the scorer contains no distance-block calls"
    assert not bare, (
        f"_distance_blocks opened without the declared rule at line(s) {bare}; "
        "pass **(distance_options or {}) so the caller's --score-* options apply")


@pytest.mark.parametrize("selection,expected", [
    ("cdr12", (1, 0, 0)), ("cdr12plus", (1, 1, 0)), ("double-cdr12", (2, 1, 0)),
    ("cdr12-fmu", (1, 0, 1)), ("cdr12plus-mhc", (1, 1, 1)),
])
def test_region_receipt_agrees_with_direct_and_prepared_distances(selection, expected):
    from vdjmatch.runner.scoring import _score_binding
    from vdjmatch.match.geometry import distance_matrix

    context = precompute_v_loop_distances(species="human", v_regions=selection)
    args = (["CASSIRSSYEQYF"], ["CASSIRSSYEQYF"], ["TRBV19*01"], ["TRBV7-9*01"])
    direct = distance_matrix(*args, v_regions=selection)
    prepared = distance_matrix(*args, v_regions=selection, v_loop_distances=context)
    assert direct.item() == prepared.item()
    receipt = _score_binding(1, False, context=context, species="human", locus="TRB")
    weights = receipt["region_weights"]
    assert weights["cdr1"] == weights["cdr2"]
    assert (weights["cdr1"], weights["cdr25"], weights.get("framework_mhc", 0)) == expected
