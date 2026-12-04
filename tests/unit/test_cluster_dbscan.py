"""DBSCAN over the receptor distance, and the rule that picks its radius.

These pin the three things that make the verb different from a threshold graph: a
border point joins a cluster without extending it, the knee is read off a convex
increasing curve, and a curve cut short by the search radius is refused rather than
given a knee that is an artefact of where the search stopped.
"""
import numpy as np
import pytest

from vdjmatch.match.cluster import (NOISE, censored_fraction, dbscan,
                                    k_distance_curve, kneedle)


def neighbourhood(pairs, count):
    """Ascending (distance, index) neighbour lists from an undirected edge list."""
    distances = [[] for _ in range(count)]
    for a, b, d in pairs:
        distances[a].append((d, b))
        distances[b].append((d, a))
    rows = [sorted(row) for row in distances]
    return ([np.array([d for d, _ in row], dtype=float) for row in rows],
            [np.array([i for _, i in row], dtype=np.int64) for row in rows])


def test_a_bridge_does_not_merge_two_dense_groups():
    """The defect single linkage has, and the reason this verb exists.

    Two triangles joined by one path through a point that is not dense enough to be
    core. A threshold graph merges them into one component; DBSCAN must not.
    """
    left = [(a, b, 1.0) for a in range(4) for b in range(a + 1, 4)]
    right = [(a, b, 1.0) for a in range(5, 9) for b in range(a + 1, 9)]
    bridge = [(3, 4, 1.0), (4, 5, 1.0)]                  # point 4 has two neighbours
    distances, indices = neighbourhood(left + right + bridge, 9)
    # minPts 4 wants three neighbours: every clique member has three, point 4 has two.
    labels = dbscan(distances, indices, eps=1.0, k=4)
    assert labels[0] == labels[1] == labels[2] == labels[3]
    assert labels[5] == labels[6] == labels[7] == labels[8]
    assert labels[0] != labels[5], "the bridge merged two dense groups"


def test_min_points_two_is_exactly_single_linkage():
    """The baseline the rest of the axis is measured against, pinned as an identity."""
    pairs = [(0, 1, 1.0), (1, 2, 1.0), (3, 4, 1.0)]
    distances, indices = neighbourhood(pairs, 6)
    labels = dbscan(distances, indices, eps=1.0, k=2)
    assert labels[0] == labels[1] == labels[2]
    assert labels[3] == labels[4] != labels[0]
    assert labels[5] == NOISE


def test_a_border_point_joins_but_does_not_extend():
    """Point 3 above has only two neighbours, so it is border, not core."""
    pairs = [(0, 1, 1.0), (1, 2, 1.0), (0, 2, 1.0), (2, 3, 1.0)]
    distances, indices = neighbourhood(pairs, 4)
    labels = dbscan(distances, indices, eps=1.0, k=3)
    assert labels[3] == labels[0], "a border point should join its core's cluster"
    assert len(set(labels)) == 1


def test_an_isolated_point_is_noise_not_its_own_cluster():
    pairs = [(0, 1, 1.0), (1, 2, 1.0), (0, 2, 1.0)]
    distances, indices = neighbourhood(pairs, 4)
    labels = dbscan(distances, indices, eps=1.0, k=3)
    assert labels[3] == NOISE


def test_eps_is_inclusive_so_a_tie_at_the_boundary_counts():
    pairs = [(0, 1, 2.0), (1, 2, 2.0), (0, 2, 2.0)]
    distances, indices = neighbourhood(pairs, 3)
    assert set(dbscan(distances, indices, eps=2.0, k=2)) == {0}
    assert set(dbscan(distances, indices, eps=1.999, k=2)) == {NOISE}


def test_the_knee_is_below_the_chord_on_a_convex_curve():
    """A k-distance curve rises slowly then turns up; the knee is that turn."""
    assert kneedle(np.array([1., 1., 1., 2., 2., 3., 9., 20., 40.])) == 3.0


def test_a_straight_line_has_no_knee():
    assert np.isnan(kneedle(np.linspace(0.0, 1.0, 9)))


def test_the_knee_ignores_points_with_no_kth_neighbour():
    assert kneedle(np.array([1., 1., 2., 3., 9., 20., 40., np.inf])) == 9.0


def test_a_point_short_of_k_neighbours_is_infinite_not_dropped():
    """Dropping it would shrink the curve and move the knee; it is censored instead."""
    distances = [np.array([1.0, 2.0]), np.array([1.0]), np.empty(0)]
    curve = k_distance_curve(distances, 2)
    assert curve[0] == 2.0
    assert np.isinf(curve[1:]).all()
    assert censored_fraction(curve) == pytest.approx(2 / 3)


def test_censoring_is_what_the_caller_checks_before_trusting_a_knee():
    assert censored_fraction(np.array([1.0, 2.0, 3.0])) == 0.0
    assert censored_fraction(np.array([])) == 1.0


def test_curve_index_agrees_with_coreness():
    """The k-distance curve must read the distance that decides coreness.

    DBSCAN's ``minPts`` counts the point itself; the neighbour rows do not, because the
    caller strips the self-match. So a point is core at ``eps`` exactly when its
    ``minPts - 1``-th *other* neighbour lies within ``eps``, and the curve the knee is
    read off has to be that same distance. Asking the curve for ``minPts`` instead reads
    one neighbour too far out and selects an ``eps`` that is systematically too large.
    """
    import numpy as np
    from vdjmatch.match.cluster import dbscan, k_distance_curve, NOISE

    rng = np.random.default_rng(20261204)
    points = rng.normal(size=(60, 2))
    full = np.linalg.norm(points[:, None, :] - points[None, :, :], axis=-1)
    distances, indices = [], []
    for i in range(len(points)):
        other = np.array([j for j in range(len(points)) if j != i])
        order = np.argsort(full[i, other])
        distances.append(full[i, other][order])
        indices.append(other[order])

    for min_points in (2, 3, 4, 6):
        curve_k = min_points - 1
        kth = np.array([row[curve_k - 1] if row.size >= curve_k else np.inf
                        for row in distances])
        # the curve is that same set of distances, sorted
        assert np.allclose(np.sort(kth), k_distance_curve(distances, curve_k))
        for eps in (0.2, 0.5, 1.0):
            labels = dbscan(distances, indices, eps, min_points)
            core = kth <= eps
            # every core point is clustered, and every cluster holds at least one core
            assert all(labels[i] != NOISE for i in np.flatnonzero(core))
            for cluster in set(labels[labels != NOISE]):
                assert core[labels == cluster].any()


def test_flat_head_has_no_knee():
    """A knee landing on a run of identical minima is degenerate, not a selection.

    Receptor populations hold many identical junctions, so the k-distance curve opens
    with a long run of zeros. The point furthest below the chord falls inside that run,
    its value is the curve minimum, and taking it would set ``eps`` to the floor --
    exact matching, reported as a selected radius.
    """
    import numpy as np
    from vdjmatch.match.cluster import kneedle

    flat = np.concatenate([np.zeros(400), np.linspace(0.0, 30.0, 40)])
    assert np.isnan(kneedle(np.sort(flat)))
    # a curve that actually turns still has one, and it lies above the minimum --
    # the guard rejects the floor, not a short head
    turning = 30.0 * np.linspace(0.0, 1.0, 440) ** 4
    knee = kneedle(np.sort(turning))
    assert np.isfinite(knee) and knee > turning.min()


def test_cluster_cli_runs_and_scales_the_knee(tmp_path):
    """The verb end to end: edges in, clusters out, knee scaled by the factor.

    The unit tests above exercise `match.cluster` directly, which left `cli.cluster.main`
    with no coverage at all -- a missing import in it passed the whole suite.
    """
    import subprocess, sys
    import numpy as np

    # two tight groups far apart, so the clustering is unambiguous at any sane eps
    rows = []
    ids = [f"r{i}" for i in range(20)]
    centres = {0: 0.0, 1: 100.0}
    place = {i: centres[i // 10] + (i % 10) for i in range(20)}
    for i in range(20):
        for j in range(20):
            if i == j:
                continue
            d = abs(place[i] - place[j])
            if d <= 20:
                rows.append((ids[i], ids[j], d))

    edges = tmp_path / "edges.tsv"
    edges.write_text("query\treference\tdistance\n"
                     + "".join(f"{q}\t{r}\t{d}\n" for q, r, d in rows))
    pop = tmp_path / "pop.tsv"
    pop.write_text("receptor_id\n" + "".join(f"{i}\n" for i in ids))
    out = tmp_path / "clusters.tsv"

    run = subprocess.run(
        [sys.executable, "-m", "vdjmatch.cli.__main__", "cluster", "--edges", str(edges),
         "--population", str(pop), "--min-points", "3", "--eps", "5",
         "--output", str(out)],
        capture_output=True, text=True, timeout=120)
    assert run.returncode == 0, run.stderr
    assert "(given)" in run.stdout
    labels = [line.split("\t")[1] for line in out.read_text().splitlines()[1:]]
    assert len(set(labels)) == 2, run.stdout


def test_near_straight_curve_has_no_knee_even_though_argmax_exists():
    """A curve 0.7% off a line gives a radius at its right-hand end; that is the search
    cutoff, not a turn. Measured on human TRB MHC class II: strength 0.007, knee 23.175
    against a search radius of 24. See antigenomics/vdjmatch#82."""
    import numpy as np

    from vdjmatch.match.cluster import MIN_STRENGTH, kneedle
    from vdjmatch.match.geometry import kneedle_radius, kneedle_strength

    straight = np.linspace(1.0, 24.0, 400)
    nearly = straight - 0.16 * np.sin(np.pi * np.linspace(0, 1, 400))
    assert kneedle_strength(nearly) < MIN_STRENGTH
    assert kneedle_radius(nearly) is not None        # an argmax exists
    assert np.isnan(kneedle(nearly))                 # and is refused

    turned = 24.0 * np.linspace(0, 1, 400) ** 4
    assert kneedle_strength(turned) > MIN_STRENGTH
    assert np.isfinite(kneedle(turned))


def test_strength_is_scale_invariant_and_zero_on_a_line():
    import numpy as np

    from vdjmatch.match.geometry import kneedle_strength

    curve = 24.0 * np.linspace(0, 1, 300) ** 3
    assert kneedle_strength(curve) == pytest.approx(kneedle_strength(curve * 977), abs=1e-12)
    assert kneedle_strength(np.linspace(0, 10, 50)) == 0.0


def test_a_point_short_of_k_neighbours_is_noise_at_every_finite_radius():
    """Its k-distance is infinite rather than its last observed neighbour's. Taking the
    nearest it happens to have would put a point with one neighbour on the curve beside
    a point with k, and the knee would read a population that is partly censored as if
    it were whole."""
    import numpy as np

    from vdjmatch.match.cluster import k_distance_curve

    curve = k_distance_curve([np.array([1.0, 2.0, 3.0]), np.array([0.5]), np.array([])], 3)
    assert curve[0] == 3.0
    assert np.isinf(curve[1]) and np.isinf(curve[2])
    assert list(curve) == sorted(curve), "the curve is sorted ascending"


def test_k_below_one_is_refused():
    import numpy as np
    import pytest

    from vdjmatch.match.cluster import k_distance_curve

    with pytest.raises(ValueError, match="k >= 1"):
        k_distance_curve([np.array([1.0])], 0)


def test_a_curve_of_fewer_than_three_points_has_no_knee():
    """Kneedle measures deviation from the chord between the ends; with two points there
    is nothing between them to deviate."""
    import numpy as np

    from vdjmatch.match.cluster import kneedle

    assert np.isnan(kneedle(np.array([1.0, 5.0])))
    assert np.isnan(kneedle(np.array([1.0, np.inf, np.inf])))
