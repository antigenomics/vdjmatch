import numpy as np
import pytest

from vdjmatch.evalue import neighborhood_curve, relative_support
from vdjmatch.evalue.neighborhood import inverse_rank_neighborhood, neighborhood_score


def test_inverse_rank_source_balance_preserves_radii_and_counts_tied_mass():
    target = np.array([[0., 0., 2.], [np.inf, np.inf, np.inf]])
    control = np.array([[0., 4.], [0., 4.]])
    score = neighborhood_score(target, control, arm="inverse-rank",
                               target_weights=[.5, .5, 2.], control_weights=[1.5, .5])
    np.testing.assert_allclose(score[0], np.log2(1.5 / 4) - np.log2(2 / 3))
    assert score[1] == -np.inf
    unit = neighborhood_score(target, control, arm="inverse-rank", target_weights=[1.] * 3)
    np.testing.assert_array_equal(unit, neighborhood_score(target, control, arm="inverse-rank"))


def test_curve_uses_fixed_exposure_ties_and_weighted_zero_mass():
    inf = np.inf
    distances = [[0, 2, 2, inf], [inf, inf, inf, inf]]
    pools = [[0, 2, inf], [0, 0, 0]]
    result = neighborhood_curve(distances, pools, control_weights=[2, 1, 1])
    assert result["supported"].tolist() == [True, False]
    np.testing.assert_array_equal(result["nearest_distance"], [0, np.nan])
    np.testing.assert_array_equal(result["second_distance"], [2, np.nan])
    assert result["kth_distance"][0] == 2
    assert result["target_neighbors"][0] == 3
    assert result["cutoff"][0] == 3
    assert result["similarity"][0] == pytest.approx(-2 / 3)
    assert result["target_area"][0] == pytest.approx(5 / 12)
    assert result["control_area"][0] == pytest.approx(7 / 12)
    assert result["target_zero_mass"][0] == 1 / 4
    assert result["control_zero_mass"][0] == 1 / 2
    assert result["target_unreached_mass"][0] == 0
    assert result["target_masked_mass"][0] == 1 / 4
    assert result["log2_enrichment"][0] == pytest.approx(np.log2((5 / 3 + .5) / 5) - np.log2((7 / 4 + .5) / 4))
    assert np.isnan(result["log2_enrichment"][1])
    hard = np.log2((3 + .5) / 5) - np.log2((9 / 4 + .5) / 4)
    assert result["hard_log2_enrichment"][0] == pytest.approx(hard)
    assert result["hard_score"][0] == pytest.approx(-2 / 3 + hard)
    assert result["early_score"][0] == pytest.approx(-2 / 3 + result["log2_enrichment"][0])
    assert result["hard_score"][1] == result["early_score"][1] == -inf


def test_exact_only_tie_band_and_empty_control():
    result = neighborhood_curve([[0, 0, 2, np.inf]], [[]])
    assert result["target_neighbors"][0] == 2
    assert result["nearest_distance"][0] == result["second_distance"][0] == 0
    assert result["target_area"][0] == result["target_zero_mass"][0] == .5
    assert result["target_unreached_mass"][0] == .25
    assert not result["enrichment_available"][0]
    assert result["log2_enrichment"][0] == 0
    assert result["hard_score"][0] == result["early_score"][0] == 0


def test_input_validation_and_zero_weights_fallback():
    expected = neighborhood_curve([[0, 2]], [[0, 2]])
    actual = neighborhood_curve([[0, 2]], [[0, 2]], control_weights=[0, 0])
    np.testing.assert_array_equal(expected["log2_enrichment"], actual["log2_enrichment"])
    with pytest.raises(ValueError, match="distances"):
        neighborhood_curve([[-1]], [[0]])
    with pytest.raises(ValueError, match="weight"):
        neighborhood_curve([[0]], [[0]], control_weights=[np.inf])


def test_score_units_scale_but_enrichment_bits_do_not():
    target = np.array([[0., 1., 2., np.inf]])
    control = np.array([[2., 4., 10.]])
    base = neighborhood_curve(target, control)
    scaled = neighborhood_curve(4 * target, 4 * control, distance_unit=4)
    for name in ("hard_score", "early_score"):
        np.testing.assert_array_equal(scaled[name], 4 * base[name])
    for name in ("hard_log2_enrichment", "log2_enrichment"):
        np.testing.assert_array_equal(scaled[name], base[name])


@pytest.mark.parametrize("weights", [None, [0, 1, 3, 3]])
def test_score_only_preserves_curve_arithmetic(weights):
    target = [[0, 2, 2, np.inf], [1, np.inf, np.inf, np.inf], [np.inf] * 4]
    control = [[0, 2, 3, np.inf], [2, 2, 0, 1], [0, 1, 1, 1]]
    diagnostics = neighborhood_curve(target, control, distance_unit=.5, control_weights=weights)
    for arm in ("hard", "early"):
        np.testing.assert_array_equal(
            neighborhood_score(target, control, arm=arm, distance_unit=.5, control_weights=weights),
            diagnostics[f"{arm}_score"],
        )


def test_inverse_rank_exposes_weighted_scores_and_repeated_radius_effect():
    target = np.full((3, 9), np.inf)
    target[0, :4] = [0, 1, 1, 4]
    target[1, 0] = 2
    control = [[1, 1, 3], [1, 2, 3], [1, 2, 3]]
    evidence = inverse_rank_neighborhood(target, control)
    first = np.log2(1.5 / 10) - np.log2(.5 / 4)
    outer = np.log2(3.5 / 10) - np.log2(2.5 / 4)
    mass = 1 + 1 / 2 + 1 / 3
    assert evidence["used_ranks"].tolist() == [3, 1, 0]
    assert evidence["similarity"][0] == pytest.approx(-(2 / 3) * (1 / 2 + 1 / 3) / mass)
    assert evidence["log2_enrichment"][0] == pytest.approx((first + (1 / 2 + 1 / 3) * outer) / mass)
    assert evidence["score"][0] == pytest.approx(evidence["similarity"][0] + evidence["log2_enrichment"][0])
    assert evidence["score"][2] == -np.inf and np.isnan(evidence["log2_enrichment"][2])
    np.testing.assert_array_equal(neighborhood_score(target, control, arm="inverse-rank"), evidence["score"])


def test_inverse_rank_shell_counts_disjoint_mass_and_repeats_tied_ranks():
    target = np.full((2, 9), np.inf)
    target[0, :4] = [1, 2, 2, 4]
    control = [[0, 1, 2, 2, np.inf], [0, 1, 2, 2, np.inf]]
    rank_weights = np.array([1, 1 / 2, 1 / 3])
    similarities = [-1, -5 / 3, -5 / 3]
    own_counts = np.array([1, 2, 2])
    control_counts = np.array([2, 2, 2])
    enrichment = np.log2((own_counts + .5) / 10) - np.log2((control_counts + .5) / 6)
    expected = rank_weights @ (similarities + enrichment) / rank_weights.sum()
    np.testing.assert_allclose(
        neighborhood_score(target, control, arm="inverse-rank-shell"), [expected, -np.inf]
    )


@pytest.mark.parametrize("unit, weights, size", [(1., None, 1400), (.75, None, 1400), (.75, [0, 1, 3, 5], 4),
                                                (.75, [0, 0, 0, 0], 4), (1., None, 0)])
def test_inverse_rank_taper_matches_scalar_reference(unit, weights, size):
    from math import ceil, isfinite, log, log2

    inf = np.inf
    target = np.full((4, 40), inf)
    target[0, :6] = [0, 0, 0, 1, 2, 4]
    target[1, :7] = [0, 0, 0, 1, 2, 4, 4]
    target[2, :3] = [.5, .5, 1.25]
    control = np.resize([0, 1, 2, inf, 4, 6000], (4, size)).astype(float)
    if size:
        control[1, 1] = 1.25
        control[2, 1] = .75
    pool_weights = [weight * size / sum(weights) for weight in weights] if weights and any(weights) else [1] * size

    def scalar(own, other):
        scores, ranks = [], []
        for rank, radius in enumerate(sorted(d for d in own if isfinite(d))[:ceil(log(len(own)))], 1):
            inside = [d for d in own if d <= radius]
            similarity = -sum(inside) / len(inside)

            def contribution(d):
                if not isfinite(d):
                    return 0
                return max(0, 1 - max(0, d - radius) / (2 * unit))

            enrichment = 0
            if len(other):
                own_mass = sum(map(contribution, own))
                other_mass = sum(w * contribution(d) for w, d in zip(pool_weights, other, strict=True))
                enrichment = log2((own_mass + .5) / (len(own) + 1)) - log2((other_mass + .5) / (len(other) + 1))
            scores.append((similarity + unit * enrichment) / rank)
            ranks.append(1 / rank)
        return sum(scores) / sum(ranks) if ranks else -inf

    expected = [scalar(own, other) for own, other in zip(target, control, strict=True)]
    actual = neighborhood_score(target, control, arm="inverse-rank-taper", distance_unit=unit, control_weights=weights)
    np.testing.assert_allclose(actual, expected, rtol=1e-13, atol=1e-13)
    if unit == 1 and size >= 1024:
        # Integral radii and controls exercise the count-bin path on the same scalar fixture.
        control[:, :] = np.ceil(control)
        target[2] = np.ceil(target[2])
        expected = [scalar(own, other) for own, other in zip(target, control, strict=True)]
        actual = neighborhood_score(target, control, arm="inverse-rank-taper")
        np.testing.assert_allclose(actual, expected, rtol=1e-13, atol=1e-13)


def test_inverse_rank_integer_binning_preserves_fractional_controls_and_masks(monkeypatch):
    from vdjmatch.evalue import neighborhood

    target = np.repeat(np.arange(16, dtype=float), 2)[None, :]
    target = np.vstack((target, np.full_like(target, np.inf), target))
    target[2, 3:] = np.inf
    distance = np.array([0, 1, np.nextafter(1., 0.), np.nextafter(1., np.inf), 2, 4097, np.inf])
    control = np.tile(distance, (3, 200))
    binned = neighborhood.inverse_rank_neighborhood(target, control)
    radii = np.array([[0., 1., 1., 2.], [np.inf] * 4, [0., 0., 1., np.inf]])
    counts = neighborhood._integer_radius_counts(control, radii, np.array([4, 0, 3]))
    np.testing.assert_array_equal(counts[0], (control[0, :, None] <= radii[0]).sum(axis=0))
    np.testing.assert_array_equal(counts[2, :3], (control[2, :, None] <= radii[2, :3]).sum(axis=0))
    monkeypatch.setattr(neighborhood, "_integer_radius_counts", lambda *_: None)
    scanned = neighborhood.inverse_rank_neighborhood(target, control)
    for name in binned:
        np.testing.assert_array_equal(binned[name], scanned[name])


def test_complete_query_tail_retains_tied_and_unsupported_neighborhood_searches():
    from vdjmatch.cli.score import _maxima_table
    from vdjmatch.evalue.directional import null_tail_probabilities

    inf = np.inf
    control = [[inf, inf]] * 5
    target_a = neighborhood_curve([[0, inf], [0, inf], [3, inf], [0, inf], [inf, inf]], control)
    target_b = neighborhood_curve([[8, inf], [8, inf], [8, inf], [0, inf], [inf, inf]], control)
    assert np.isnan(target_a["second_distance"]).all()
    for arm in ("hard_score", "early_score"):
        scores = np.column_stack((target_a[arm], target_b[arm]))
        observed = _maxima_table(["query"], scores[:1], ["A", "B"], None)
        nulls = _maxima_table(["equal", "lower", "tied", "absent"], scores[1:], ["A", "B"], "fixture")
        assert observed["target"].to_list() == ["A"]
        assert nulls["tied"].to_list() == [False, False, True, False]
        assert nulls["score"].null_count() == 2
        combined, _ = null_tail_probabilities(observed, nulls)
        assert combined["E_null"].to_list() == [1 / 4]
        assert combined["p_null"].to_list() == [2 / 5]


def test_inverse_rank_distinct_radii_count_tied_keys_once_per_inclusive_ball():
    target = np.full((3, 9), np.inf)
    target[0, :5] = [0, 0, 0, 2, 4]
    target[1, :2] = [1, 1]
    control = [[0, 2, 5], [0, 2, 5], [0, 2, 5]]
    result = inverse_rank_neighborhood(target, control, distinct_radii=True)
    radii_weights = np.array([1, 1 / 2, 1 / 3])
    similarity = radii_weights @ [0, -2 / 4, -6 / 5] / radii_weights.sum()
    log_ratio = np.log2((np.array([3, 4, 5]) + .5) / 10) - np.log2((np.array([1, 2, 2]) + .5) / 4)
    enrichment = radii_weights @ log_ratio / radii_weights.sum()
    assert result["used_ranks"].tolist() == [3, 1, 0]
    assert result["similarity"][0] == pytest.approx(similarity)
    assert result["log2_enrichment"][0] == pytest.approx(enrichment)
    assert result["score"][0] == pytest.approx(similarity + enrichment)
    assert result["score"][1] == pytest.approx(-1 + np.log2(2.5 / 10) - np.log2(1.5 / 4))
    assert result["score"][2] == -np.inf
    np.testing.assert_array_equal(
        neighborhood_score(target, control, arm="inverse-rank-distinct"), result["score"],
    )


@pytest.mark.parametrize("arm", ["inverse-rank", "inverse-rank-distinct",
                                 "inverse-rank-shell", "inverse-rank-taper"])
@pytest.mark.parametrize("control", [[8, 9, 10, 11], []])
def test_native_rank_aggregates_preserve_the_dense_score(arm, control):
    from seqtree.gapblock import RankedNeighborhood
    from vdjmatch.evalue.neighborhood import _ranked_neighborhood_score

    distances = np.array([
        [0, 0, 1, 2, 2, 9, np.inf, np.inf, 0, 1, 2, np.inf],
        [0, 2, 2, 2, 5, 6, 8, 9, 2, 2, 3, 5],
        [np.inf] * 8 + [0, 1, 2, 3],
    ])
    own = list(range(8))
    ranked = RankedNeighborhood([own], [control])
    aggregates = ranked.reduce(distances, distinct=arm == "inverse-rank-distinct",
                               taper_unit=1.0 if arm == "inverse-rank-taper" else 0.0, threads=2)
    native = _ranked_neighborhood_score(np.asarray(aggregates), len(own), len(control), arm)
    dense = neighborhood_score(distances[:, own], distances[:, control], arm=arm)
    np.testing.assert_array_equal(native, dense)


@pytest.mark.parametrize("selected", [None, [1]])
@pytest.mark.parametrize("arm,fractional,weighted,masked", [
    ("inverse-rank", False, False, True),
    ("transfer-1", False, False, True),
    ("transfer-12", True, False, True),
    ("rank-decision", True, False, True),
    ("inverse-rank-distinct", True, False, False),
    ("inverse-rank-shell", True, False, True),
    ("inverse-rank-taper", True, False, True),
    ("inverse-rank", True, True, True),
])
def test_native_rank_replay_matches_legacy_blocks(monkeypatch, selected, arm, fractional, weighted, masked):
    import polars as pl
    from seqtree import gapblock
    from vdjmatch.cli import score as replay

    rng = np.random.default_rng(23)
    distances = rng.integers(0, 10, size=(5, 48)).astype(float)
    if fractional:
        distances /= 3.1
    distances[-1] = np.inf
    distances[0, 0] = distances[0, 16] = 0
    references = pl.DataFrame({"cdr3b": [f"key-{i // 2}" for i in range(48)], "ref_index": range(48)})
    queries = references[[0, 16, 20, 7, 9]]
    targets = pl.DataFrame({"epitope": ["a", "b"]})
    groups = [np.arange(0, 16), np.arange(16, 32)]
    others = [np.arange(0, 48)] * 2
    source_masks = [([0], [16]), ([16], [0])] if masked else None
    monkeypatch.setattr(replay, "_distance_blocks",
                        lambda _queries, fixed, *_args, **_kw: iter(
                            [(np.arange(5), np.ascontiguousarray(distances[:, fixed["ref_index"]]), None)]
                        ))

    def pool_weights(_fixed, _targets, members, controls, *_):
        return [dict(target_weights=np.arange(1, len(own) + 1) / 7,
                     control_weights=np.arange(len(other)) / 9)
                for own, other in zip(members, controls, strict=True)]

    def run(threads):
        return list(replay._neighborhood_blocks(
            queries, references, targets, groups, others, None, arm=arm,
            threads=threads, exclude_exact=False, locus="TRB", columns=48,
            source_masks=source_masks, target_indices=selected,
            distance_options={"cost_table_scale": 3.1} if fractional else None,
            pool_weights=pool_weights if weighted else None, parallel_reduction=weighted,
        ))[0][1]

    serial, parallel = run(1), run(2)
    monkeypatch.delattr(gapblock, "RankedNeighborhood")
    assert serial.tobytes() == run(1).tobytes()
    assert parallel.tobytes() == run(2).tobytes()


def test_taper_keeps_dense_float64_arithmetic():
    from vdjmatch.evalue.neighborhood import _tapered_count

    distances = np.asfortranarray([
        [-0., .1, .2, 1.5, 2.6, np.inf],
        [.1, 0., 1.5, np.finfo(float).max, .7, 2.],
    ])
    radius = np.array([[.2], [1.5]])
    for unit in (1., .3, np.finfo(float).tiny):
        for weights in (None, np.arange(1, 7) / 9):
            old = np.subtract(distances, radius)
            np.maximum(old, 0, out=old)
            with np.errstate(over="ignore"):
                old /= unit
            old *= -.5
            old += 1
            np.maximum(old, 0, out=old)
            expected = old.sum(axis=1) if weights is None else old @ weights
            assert _tapered_count(distances, radius, unit, weights).tobytes() == expected.tobytes()


def test_relative_support_scale_and_float64_limits():
    scores = np.array([-2148., -4., 0., 4., 2048., -2150., -np.inf, np.nan])
    expected = [np.finfo(float).smallest_subnormal, .25, 1., 4., np.nan, np.nan, np.nan, np.nan]
    np.testing.assert_equal(relative_support(scores, distance_unit=2), expected)
    assert np.isfinite(relative_support(np.nextafter(1024., 0.)))
    assert np.isnan(relative_support(1., distance_unit=np.finfo(float).smallest_subnormal))
    for unit in (0., -1., np.nan, np.inf):
        with pytest.raises(ValueError, match="distance unit"):
            relative_support(0., distance_unit=unit)
    evidence = inverse_rank_neighborhood([[1., 3.]], [[2., 4.]], distance_unit=2)
    np.testing.assert_equal(evidence["relative_support"], np.exp2(evidence["score"] / 2))
