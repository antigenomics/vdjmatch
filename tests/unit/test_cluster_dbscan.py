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
