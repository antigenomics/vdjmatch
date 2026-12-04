r"""DBSCAN over a receptor distance, with the radius chosen by a stated rule.

Single-linkage connected components at a threshold is the weakest clustering a graph
admits: one bridging edge merges two groups outright, so purity collapses as the
threshold grows. DBSCAN fixes exactly that defect without adding a fitted parameter.

A point is a **core point** when at least :math:`k` points lie within
:math:`\varepsilon`, **counting itself**, which is DBSCAN's own definition of
``minPts`` -- so :math:`k` of 2 asks for one neighbour and is exactly single linkage,
and the separation only begins at :math:`k \ge 3`. Core points within :math:`\varepsilon` of each other join the same
cluster; a non-core point within :math:`\varepsilon` of a core point is a **border
point** and joins that cluster *without extending it*; everything else is noise. The
chain therefore runs only through dense regions, and a single edge between two dense
groups cannot merge them.

Two parameters, each with a selection rule rather than a fitted value:

``k`` (``--min-points``)
    The point count, itself included, that makes a point core. Two is the smallest
    value that clusters anything, and it reproduces single linkage exactly, so it is
    the honest baseline to measure the rest of the axis against rather than a default
    to prefer.

:math:`\varepsilon` (``--eps`` or the knee rule)
    The Kneedle knee of the k-distance curve: sort every point's distance to its k-th
    nearest neighbour ascending, normalise both axes to the unit square, and take the
    point of greatest vertical distance above the chord from first to last. That is how
    DBSCAN's own literature picks :math:`\varepsilon`, and it reads the radius off the
    population rather than off a benchmark outcome.

Ties at the boundary are kept: ``<=`` throughout, so a neighbour exactly at
:math:`\varepsilon` counts, and two points at identical distance are never split.
"""
from __future__ import annotations

import numpy as np

#: A cluster of one is not a cluster.
MIN_POINTS = 2

NOISE = -1


def k_distance_curve(neighbours: list[np.ndarray], k: int) -> np.ndarray:
    """Each point's distance to its k-th nearest neighbour, ascending.

    A point with fewer than ``k`` neighbours inside the search radius has no k-th
    distance; it is returned as infinity, which places it past every knee and leaves it
    noise at any finite radius rather than silently dropping it from the curve.
    """
    if k < 1:
        raise ValueError("k-distance needs k >= 1")
    kth = np.array([row[k - 1] if row.size >= k else np.inf for row in neighbours])
    return np.sort(kth)


def censored_fraction(curve: np.ndarray) -> float:
    """Share of the population with no k-th neighbour inside the search radius.

    The k-distance curve DBSCAN selects on is convex and increasing: it rises slowly
    through the dense core and then turns sharply upward. A search radius that cuts the
    curve before that turn returns only the lower, concave-looking part, and a knee read
    off it is an artefact of where the search stopped rather than of the population. The
    caller checks this before trusting a knee.
    """
    return float(np.mean(~np.isfinite(curve))) if curve.size else 1.0


def kneedle(curve: np.ndarray) -> float:
    """The Kneedle knee of an ascending curve, as a value on that curve.

    Both axes are normalised to the unit square, so the knee is scale-free. A sorted
    k-distance curve is **convex and increasing** -- it rises slowly through the dense
    core of the population and then turns sharply upward on the sparse tail -- so its
    knee is the point lying furthest *below* the chord joining the first and last finite
    points, which is where that turn happens. A curve with no interior point below the
    chord -- a straight line, or fewer than three finite points -- has no knee, and the
    caller is told so with ``nan`` rather than handed an endpoint as if it were one.
    """
    finite = curve[np.isfinite(curve)]
    if finite.size < 3 or finite[-1] <= finite[0]:
        return float("nan")
    x = np.linspace(0.0, 1.0, finite.size)
    y = (finite - finite[0]) / (finite[-1] - finite[0])
    below = x - y
    index = int(np.argmax(below))
    if below[index] <= 0:
        return float("nan")
    return float(finite[index])


def dbscan(neighbours: list[np.ndarray], indices: list[np.ndarray],
           eps: float, k: int = MIN_POINTS) -> np.ndarray:
    """Cluster labels, with ``NOISE`` for unclustered points.

    ``neighbours[i]`` holds the ascending distances from point ``i`` and ``indices[i]``
    the matching point ids, both already restricted to the search radius. ``eps`` must
    not exceed that radius, or the neighbourhoods are truncated and the clustering is
    silently wrong, so the caller is required to pass one that does not.
    """
    count = len(neighbours)
    within = [ids[dist <= eps] for dist, ids in zip(neighbours, indices)]
    # minPts counts the point itself, so a core point needs k-1 neighbours.
    core = np.array([ids.size >= k - 1 for ids in within])

    labels = np.full(count, NOISE, dtype=np.int64)
    cluster = 0
    for seed in range(count):
        if not core[seed] or labels[seed] != NOISE:
            continue
        # Breadth-first over core points only: a border point joins the cluster but is
        # never expanded from, which is what stops two dense groups chaining together.
        labels[seed] = cluster
        frontier = [seed]
        while frontier:
            point = frontier.pop()
            for other in within[point]:
                if labels[other] == NOISE:
                    labels[other] = cluster
                    if core[other]:
                        frontier.append(other)
        cluster += 1
    return labels
