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

The radius is measured in the **mutual reachability** of
:func:`mutual_reachability` by default: each pair is raised to the larger of the two
points' core distances, so one radius behaves as a locally adaptive one. A catalogue's
density varies several-fold between targets inside a single lane -- median 4-distance
spans 3.56x across the 29 human TRB MHC class II epitopes carrying at least 30 receptors
-- and a single global radius is exactly what that defeats. Measured at matched retention
over 65 (cohort, retention) cells across 13 cohorts, it gains 0.0443 adjusted Rand on the
untransformed distance and wins 48 of them, for 0.0266 purity. The untransformed distance
remains available as ``--geometry raw`` and is the baseline every earlier clustering here
was read at.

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


def core_distances(distances: list[np.ndarray], k: int) -> np.ndarray:
    """Each point's distance to its k-th nearest listed neighbour, in point order.

    Same quantity :func:`k_distance_curve` sorts, kept unsorted because the mutual
    reachability transform needs it per point. Infinity where the point has fewer than
    ``k`` neighbours inside the search radius.
    """
    return np.array([row[k - 1] if row.size >= k else np.inf for row in distances])


def _resorted(distances, neighbours, transformed):
    """Re-sort each point's neighbours ascending under a transformed distance."""
    out_d, out_n = [], []
    for values, ids in zip(transformed, neighbours):
        order = np.argsort(values, kind="stable")
        out_d.append(np.asarray(values)[order])
        out_n.append(np.asarray(ids)[order])
    return out_d, out_n


def length_normalised(distances: list[np.ndarray], neighbours: list[np.ndarray],
                      lengths: np.ndarray):
    r"""Divide each pair distance by the mean junction length of the two receptors.

    **The TCR-specific fact this corrects, measured rather than assumed.** Inside a
    search radius the pair distance barely depends on how long the compared junctions
    are -- Pearson :math:`r` of +0.0903 on the three-pMHC co-staining panel and +0.0363
    on the balanced VDJdb human TRB MHC II lane, over equal-length pairs. A point's
    *k-distance* depends on it strongly: +0.4398 and +0.3047, and on the panel the
    median 4-distance runs from 25.41 at junction length 13 to 37.20 at length 17,
    +1.71 units per residue. Long junctions are not scored on a larger scale; they are
    **sparser**, because their sequence space is larger and the catalogue samples it no
    more deeply. One global :math:`\varepsilon` is therefore a strictly harder criterion
    for a long CDR3 than for a short one, which is a property of the alphabet rather
    than of antigen recognition.

    Dividing by the mean compared length removes it: the same correlation falls to
    -0.1478 and -0.0281. It is the same move that makes sequence identity a fraction
    rather than a count, it introduces no parameter, and the resulting radius is a cost
    per residue, which is the unit the reader can carry between lanes of different
    length distributions.

    ``lengths`` is in point order, counting every compared residue -- for a paired
    receptor, both junctions, because both are scored.
    """
    if np.any(lengths <= 0):
        raise ValueError("every receptor needs a positive compared length")
    scaled = [values / ((lengths[point] + lengths[ids]) / 2)
              for point, (values, ids) in enumerate(zip(distances, neighbours))]
    return _resorted(distances, neighbours, scaled)


def mutual_reachability(distances: list[np.ndarray], neighbours: list[np.ndarray],
                        k: int):
    r"""Raise each pair distance to the larger of the two points' core distances.

    :math:`d_{\text{mreach}}(a,b) = \max\{\operatorname{core}_k(a),
    \operatorname{core}_k(b), d(a,b)\}`, which is HDBSCAN's transform. It leaves
    distances inside dense regions alone and inflates them around sparse points, so a
    single :math:`\varepsilon` behaves like a **locally adaptive** one: a cluster in a
    sparsely sampled part of the catalogue is no longer required to meet the density of
    the most heavily sampled part.

    That is the failure mode the balanced VDJdb lanes actually have. Median 4-distance
    spans **3.56x** across the 29 human TRB MHC II epitopes carrying at least 30
    receptors (8.40 to 29.88) and only **1.09x** across the three labels of the
    co-staining panel, so the correction is aimed at the catalogue, not at the panel.

    No parameter is added: ``k`` is ``minPts - 1``, the same count that already decides
    which points are core. A point with fewer than ``k`` neighbours inside the search
    radius has an infinite core distance and so is noise at every finite radius, which
    is what a point of unmeasurable density should be.
    """
    core = core_distances(distances, k)
    raised = [np.maximum(np.maximum(core[point], core[ids]), values)
              for point, (values, ids) in enumerate(zip(distances, neighbours))]
    return _resorted(distances, neighbours, raised)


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
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components

    count = len(neighbours)
    # The rows are sorted ascending, so the prefix inside eps is a binary search rather
    # than a scan: at 14 million edges and a sweep of radii, that difference is the
    # difference between a measurement and an overnight job.
    kept = np.array([np.searchsorted(dist, eps, side="right") for dist in neighbours])
    # minPts counts the point itself, so a core point needs k-1 neighbours.
    core = kept >= k - 1
    if not core.any():
        return np.full(count, NOISE, dtype=np.int64)

    rows = np.repeat(np.arange(count), kept)
    cols = np.concatenate([ids[:take] for ids, take in zip(indices, kept)]) if rows.size \
        else np.empty(0, dtype=np.int64)

    # Chaining runs through core points only, so the clusters are the connected
    # components of the core-to-core subgraph; a border point joins one without ever
    # extending it, which is what stops two dense groups merging on one bridging edge.
    spine = core[rows] & core[cols]
    component = connected_components(
        coo_matrix((np.ones(int(spine.sum()), dtype=np.int8), (rows[spine], cols[spine])),
                   shape=(count, count)), directed=False)[1]
    # Number clusters by their lowest-indexed core point, which is the order a scan from
    # the first seed would have produced, so the labels are stable and reproducible.
    seeds = np.full(component.max(initial=-1) + 1, count, dtype=np.int64)
    np.minimum.at(seeds, component[core], np.flatnonzero(core))
    order = np.full_like(seeds, NOISE)
    order[np.argsort(seeds, kind="stable")[:np.count_nonzero(seeds < count)]] = \
        np.arange(int(np.count_nonzero(seeds < count)))
    labels = np.where(core, order[component], NOISE)

    # A border point takes the lowest-numbered cluster holding a core neighbour, which
    # is the one a scan in seed order reaches first.
    border = ~core[rows] & core[cols]
    if border.any():
        claim = np.full(count, np.iinfo(np.int64).max, dtype=np.int64)
        np.minimum.at(claim, rows[border], labels[cols[border]])
        taken = claim < np.iinfo(np.int64).max
        labels[taken] = claim[taken]
    return labels
