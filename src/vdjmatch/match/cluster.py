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


def neighbourhood_enrichment(neighbours: list[np.ndarray], eps: float,
                             mass: np.ndarray) -> np.ndarray:
    """Observed neighbours over the mass the rearrangement model puts in that neighbourhood.

    DBSCAN makes a point core on a raw neighbour count, which a short generic junction
    earns for being generic rather than for having been selected. ``mass[i]`` is receptor
    ``i``'s inclusive Hamming-one generation probability -- the model's own answer to how
    crowded its immediate neighbourhood should be -- so

        E_i = k_i / mass_i,   k_i = neighbours of i within ``eps``

    is observed over expected up to one factor shared by every receptor. Only the RANKING
    of ``E`` is used, and a ranking does not see that factor, which is what lets ``eps``
    stay in the scoring rule's own units while the expectation is a Hamming-one mass. No
    conversion between the two is assumed and no constant is fitted.

    A receptor with no mass recorded gets ``inf``: an absent expectation is not evidence
    against the receptor, so it is never gated out for missing data.
    """
    counts = np.array([np.searchsorted(dist, eps, side="right") for dist in neighbours])
    with np.errstate(divide="ignore", invalid="ignore"):
        enrichment = np.where(np.isfinite(mass) & (mass > 0), counts / mass, np.inf)
    return enrichment


def cluster_enrichment(labels: np.ndarray, enrichment: np.ndarray) -> np.ndarray:
    """Median ``neighbourhood_enrichment`` per cluster, aligned to ``labels``.

    The median rather than the mean, because one receptor with no recorded mass carries
    ``inf`` and would take a mean with it. ``NOISE`` points get ``nan``.
    """
    out = np.full(labels.shape, np.nan, dtype=float)
    for cluster in np.unique(labels[labels != NOISE]):
        members = labels == cluster
        out[members] = float(np.median(enrichment[members]))
    return out


def _single_linkage(distances: list[np.ndarray], indices: list[np.ndarray],
                    eps: float) -> np.ndarray:
    """Merge events of the single-linkage dendrogram, ascending: (left, right, height, size).

    Built from the minimum spanning forest of the thresholded graph. A pair the search did
    not return is at least ``eps`` away, so what the search gives is a forest; its
    components are joined at ``eps``, the one height the data supports for them. Every such
    join is at the same height, so none of them can ever look like a split.
    """
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import minimum_spanning_tree

    count = len(distances)
    kept = np.array([np.searchsorted(dist, eps, side="right") for dist in distances])
    rows = np.repeat(np.arange(count), kept)
    cols = np.concatenate([ids[:take] for ids, take in zip(indices, kept)]) \
        if rows.size else np.empty(0, dtype=np.int64)
    values = np.concatenate([dist[:take] for dist, take in zip(distances, kept)]) \
        if rows.size else np.empty(0)
    # A zero distance is a real pair; a zero in a sparse matrix is an absent one, so exact
    # duplicates are nudged to the smallest positive float and stay the closest pair there is.
    floor = np.nextafter(0.0, 1.0)
    tree = minimum_spanning_tree(coo_matrix((np.maximum(values, floor), (rows, cols)),
                                            shape=(count, count)).tocsr()).tocoo()
    order = np.argsort(tree.data, kind="stable")
    edges = [(int(tree.row[i]), int(tree.col[i]), float(tree.data[i])) for i in order]

    parent = np.arange(count)

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return int(x)

    for a, b, _ in edges:
        parent[find(a)] = find(b)
    seen, bridges = [], []
    for point in range(count):
        root = find(point)
        if root not in seen:
            if seen:
                bridges.append((seen[0], point, float(eps)))
            seen.append(root)

    parent = np.arange(count)
    node = {i: i for i in range(count)}
    size = {i: 1 for i in range(count)}
    merges, nxt = [], count
    for a, b, height in edges + bridges:
        ra, rb = find(a), find(b)
        if ra == rb:
            continue
        parent[ra] = rb
        left, right = node[ra], node[rb]
        merges.append((left, right, height, size[left] + size[right]))
        node[rb] = nxt
        size[nxt] = size[left] + size[right]
        nxt += 1
    return np.array(merges, dtype=float) if merges else np.empty((0, 4))


def _condensed_tree(merges: np.ndarray, count: int, min_cluster_size: int):
    """HDBSCAN's condensed tree: (parent cluster, child, lambda, child size) per row.

    Walking the dendrogram from the root, a merge whose two sides are both at least
    ``min_cluster_size`` is a true split and makes two child clusters. Otherwise the small
    side is not a cluster at all, so its points simply fall out of the parent at that
    height and the parent carries on. ``lambda`` is ``1 / height``: points that survive to
    a large lambda stayed together down to a small distance.
    """
    root = count + len(merges) - 1
    def members(node):
        stack, out = [int(node)], []
        while stack:
            x = stack.pop()
            if x < count:
                out.append(x)
            else:
                out_left, out_right = merges[x - count][:2]
                stack += [int(out_left), int(out_right)]
        return out

    def weight(node):
        return 1 if node < count else int(merges[int(node) - count][3])

    rows, label, nxt = [], {root: root}, root + 1
    stack = [root]
    while stack:
        node = stack.pop()
        if node < count:
            continue
        left, right, height, _ = merges[node - count]
        left, right = int(left), int(right)
        # Exact duplicates merge at zero height, so their lambda is infinite -- which is
        # the right answer, not an error: a cluster of identical receptors never comes
        # apart. `inf` sums without overflowing where a large finite stand-in does not.
        lam = 1.0 / height if height > np.sqrt(np.finfo(float).tiny) else np.inf
        big = [side for side in (left, right) if weight(side) >= min_cluster_size]
        if len(big) == 2:
            for side in (left, right):
                label[side] = nxt
                rows.append((label[node], nxt, lam, weight(side)))
                nxt += 1
                stack.append(side)
        else:
            for side in (left, right):
                if big and side == big[0]:
                    label[side] = label[node]
                    stack.append(side)
                else:
                    for point in members(side):
                        rows.append((label[node], point, lam, 1))
    return rows, root


def _selected_clusters(rows, root, count):
    """The leaf-to-root stability choice: keep a cluster only when it is more stable than
    its children put together.

    Stability of a cluster is the total lambda its points spend inside it --
    ``sum(lambda_fallout - lambda_birth)`` -- so a cluster that survives over a long range
    of radii beats one that is an artefact of where the cut happened to fall. This is the
    whole reason to prefer HDBSCAN over a dendrogram cut, and it introduces no parameter.
    """
    birth = {root: 0.0}
    children = {}
    for parent, child, lam, _ in rows:
        if child >= count:
            birth[child] = lam
            children.setdefault(parent, []).append(child)
    stability = {c: 0.0 for c in birth}
    for parent, child, lam, _ in rows:
        if child < count:
            stability[parent] = stability.get(parent, 0.0) + (lam - birth[parent])
    chosen, order = {}, sorted(birth, key=lambda c: birth[c], reverse=True)
    for cluster in order:
        kids = children.get(cluster, [])
        below = sum(stability[k] for k in kids)
        if kids and below > stability[cluster]:
            stability[cluster] = below
            chosen[cluster] = False
        else:
            chosen[cluster] = True
            for kid in kids:
                for drop in [kid] + children.get(kid, []):
                    chosen[drop] = False
    return {c for c, keep in chosen.items() if keep and c != root}


def hdbscan(distances: list[np.ndarray], indices: list[np.ndarray], eps: float,
            k: int = MIN_POINTS) -> np.ndarray:
    """HDBSCAN* over the same neighbourhoods DBSCAN reads, with ``NOISE`` for the rest.

    DBSCAN cuts the hierarchy at one radius, so a population whose groups are dense at
    different scales cannot be read at all: the radius that resolves the tight groups
    leaves the loose ones as noise, and the radius that reaches the loose ones merges the
    tight ones. HDBSCAN keeps whichever clusters persist longest across the whole range
    instead of cutting anywhere, which is why it needs no radius to be chosen.

    It adds no parameter either. ``min_cluster_size`` is ``minPts``, the count that already
    decides what a dense group is, and the mutual-reachability transform is the one the
    ``mutual-reachability`` geometry already applies. ``eps`` still bounds the graph,
    because the edges were searched to a radius and a pair beyond it is absent rather than
    far.

    Written here rather than taken from scikit-learn, whose sparse precomputed path refuses
    a graph with more than one connected component -- which a receptor graph at any useful
    radius always has.
    """
    count = len(distances)
    reachable, order = mutual_reachability(distances, indices, k)
    merges = _single_linkage(reachable, order, float(eps))
    if not len(merges):
        return np.full(count, NOISE, dtype=np.int64)
    rows, root = _condensed_tree(merges, count, max(k, 2))
    keep = _selected_clusters(rows, root, count)
    labels = np.full(count, NOISE, dtype=np.int64)
    if not keep:
        return labels

    def members(node):
        stack, out = [int(node)], []
        while stack:
            x = stack.pop()
            if x < count:
                out.append(x)
            else:
                left, right = merges[x - count][:2]
                stack += [int(left), int(right)]
        return out

    # A condensed cluster owns every point that had not yet fallen out of it.
    owned = {cluster: [] for cluster in keep}
    for parent, child, _, _ in rows:
        if child < count and parent in owned:
            owned[parent].append(child)
    # Points still inside a kept cluster when the walk ended belong to it as well.
    for number, cluster in enumerate(sorted(keep)):
        for point in owned[cluster]:
            labels[point] = number
    return labels
