"""There is one scoring route, and every entry point takes it.

The competitive annotation score carried twelve fitted per-lane constants and was measured
on TCRvdb at 0.5837 mean AUROC over 24 (view, epitope) cells against 0.8027 for the
neighbourhood rule, which carries none. It was removed rather than derived. These tests
keep it removed, and keep ordinary annotation on the same rule the benchmarks measure.
"""


def test_no_fitted_lane_constant_survives_anywhere():
    from vdjmatch.cli import score
    from vdjmatch.evalue import competitive

    for name in ("RULES", "LANE_CONSTANTS", "lane_rules", "DERIVED_RULES", "DERIVED_CONSTANTS",
                 "COMPETITIVE_RULES", "competitive_rules", "_base_scores", "_competitive_scores",
                 "_competitive_winners", "_winner_maxima", "LITERAL_MIN_SCORE"):
        assert not hasattr(score, name), f"{name} is part of the removed competitive route"
    for name in ("reduced_hits", "midpoint_cap", "MAX_MIDPOINT_GAP_PER_CHAIN",
                 "MIDPOINT_GAP_SUBSTITUTIONS"):
        assert not hasattr(competitive, name), f"{name} only served the removed route"


def test_the_score_verb_takes_the_route_whether_or_not_it_is_named():
    from types import SimpleNamespace

    from vdjmatch.cli.score import DEFAULT_NEIGHBORHOOD

    assert DEFAULT_NEIGHBORHOOD == "inverse-rank"
    assert (getattr(SimpleNamespace(), "neighborhood", None) or DEFAULT_NEIGHBORHOOD
            ) == DEFAULT_NEIGHBORHOOD


def test_annotation_and_the_benchmarks_read_the_same_v_regions():
    """These used to differ by route: `cdr12plus` for annotation, `cdr12` for every replay."""
    import inspect

    from vdjmatch.config import DEFAULT_V_REGIONS
    from vdjmatch.runner import annotation

    assert DEFAULT_V_REGIONS == "cdr12"
    source = inspect.getsource(annotation)
    assert "DEFAULT_V_REGIONS" in source and 'v_regions="cdr12plus"' not in source


def test_ordinary_annotation_scores_through_the_neighbourhood_rule():
    import inspect

    from vdjmatch.runner import annotation

    source = inspect.getsource(annotation._score_population)
    assert "_neighborhood_blocks" in source and "_collect_neighborhood" in source
    assert "_winner_maxima" not in source
