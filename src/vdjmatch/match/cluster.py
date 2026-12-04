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

:math:`\varepsilon` (``--eps``, or the knee rule times ``--eps-factor``)
    The Kneedle knee of the k-distance curve: sort every point's distance to its k-th
    nearest neighbour ascending, normalise both axes to the unit square, and take the
    point of greatest vertical distance below the chord from first to last. That is how
    DBSCAN's own literature picks :math:`\varepsilon`, and it reads the radius off the
    population rather than off a benchmark outcome.

    The raw knee over-merges, and measurably so: on the mouse TRB catalogue (4,435
    receptors over 28 epitopes) it lands at 12.1 to 15.4 weighted units, where one
    component already holds 1,361 to 3,684 receptors and modal-epitope purity has fallen
    to 0.10--0.34. The separating region is 4 to 8 units, purity 0.65 to 0.91. So
    :math:`\varepsilon := \text{knee} \times f`, with :math:`f` taken from
    ``mir.bench.metrics.cluster``, the owning implementation, which records the same
    correction and the same magnitude (~0.3--0.4) for a PCA embedding of a different
    receptor representation. The factor is adopted, not fitted here; our measurement
    puts the separating region at knee times 0.33 to 0.43 across ``k`` of 3, 4 and 6,
    which is the stable operating region that value sits in.

Ties at the boundary are kept: ``<=`` throughout, so a neighbour exactly at
:math:`\varepsilon` counts, and two points at identical distance are never split.
"""
from __future__ import annotations

import numpy as np

#: A cluster of one is not a cluster.
MIN_POINTS = 2

#: The raw Kneedle knee sits above the density scale that separates antigens, in this
#: metric as in ``mir.bench.metrics.cluster``'s PCA embedding, so the knee is scaled by
#: this fraction. Adopted from that owning implementation; see the module docstring for
#: the measurement that puts our own separating region in the same place.
EPS_FACTOR = 0.4

#: Smallest chord deviation that counts as a knee. Ten of the twelve VDJdb clustering
#: lanes deviate 0.069 to 0.182; the two that select a radius within 4% of the search cap
#: deviate 0.007 and 0.012, so any boundary in the sixfold gap between them separates the
#: same two groups. 0.05 is ``vdjdb.motifs.tcremp.knee``'s ``min_strength``, already in
#: use on a different curve in this organisation, and it falls inside that gap -- taken
#: rather than fitted. See antigenomics/vdjmatch#82.
MIN_STRENGTH = 0.05


NOISE = -1


def k_distance_curve(neighbours: list[np.ndarray], k: int) -> np.ndarray:
    """Each point's distance to its k-th nearest *listed* neighbour, ascending.

    ``k`` counts the rows of ``neighbours[i]``, which hold **other** points only -- the
    caller strips the self-match before building them. DBSCAN's ``minPts`` counts the
    point *itself*, so the distance that decides whether a point is core at ``minPts``
    is its ``minPts - 1``-th **other** neighbour, and that is the ``k`` to ask for here.
    Passing ``minPts`` straight through reads the curve one neighbour too far out and
    selects an ``eps`` that is systematically too large, which over-merges -- the same
    off-by-one ``mir.bench.metrics.estimate_dbscan_eps`` documents from the other side,
    where sklearn keeps the zero-distance self-match in column 0 and the k-th other
    neighbour is column ``k`` of a ``k+1``-neighbour query.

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
    """The knee of an ascending k-distance curve, as a value on that curve.

    The selection is :func:`vdjmatch.match.geometry.kneedle_radius`, which already owns
    offline Kneedle for this package -- unit-square normalisation, the convex difference
    curve, local maxima and the confirmed-knee check at sensitivity 1. This adds only
    the two things a k-distance curve needs on top of it, both of which say *the curve
    has no knee* rather than moving the one it has. Measured, the selection itself is
    sound: over the twelve VDJdb clustering lanes the confirmed-knee walk and the plain
    maximum of the same difference curve agree to three decimals on seven lanes and
    within 0.2 weighted units on four more.

    **Censored points are dropped before selection.** A point short of its k-th
    neighbour inside the search radius enters the curve as infinity, which
    ``kneedle_radius`` rejects outright; the caller has already refused the curve if too
    many are censored, so the rest is selected on the finite part.

    **A knee at the curve's floor is not a knee.** The curve has not turned by it, so
    taking it would set the radius to the floor and reduce DBSCAN to exact matching
    while reporting a selected radius. This is a run of exact zeros at the head of the
    curve -- receptors carrying ``k - 1`` identical neighbours -- with the turn falling
    inside it. Measured: human paired MHC class I opens with 16.8% zeros and its knee
    lands at fraction 0.167, human TRA class II 4.1% at 0.040, human paired class II
    3.0% at 0.028, while human TRA class I has 5.8% zeros and its knee at 0.830. The
    head's size alone does not decide it; whether the turn falls inside it does. This is
    the rule :func:`~vdjmatch.match.geometry.regularize_reference_radii` already states
    for reference radii -- a zero knee is unavailable, never an exact-only ball.

    **A curve that is straight has no knee to find.** On an increasing curve the argmax
    of a near-flat difference lands near the right-hand end, which is where the search
    truncated the curve rather than anything in the data, and the radius it returns is
    at the search cap and merges the population into one cluster.
    :func:`~vdjmatch.match.geometry.kneedle_strength` is that test and
    :data:`MIN_STRENGTH` the floor.

    ``nan`` says there is no knee; the caller reports which of the three it was.
    """
    from .geometry import kneedle_radius, kneedle_strength

    finite = curve[np.isfinite(curve)]
    if finite.size < 3:
        return float("nan")
    if kneedle_strength(finite) < MIN_STRENGTH:
        return float("nan")
    knee = kneedle_radius(finite)
    if knee is None or knee <= finite.min():
        return float("nan")
    return float(knee)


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
