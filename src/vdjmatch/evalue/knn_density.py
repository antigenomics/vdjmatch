"""Neighbourhood density as a ratio of two k-nearest-neighbour estimates.

The evidence that a receptor belongs to a target is that the target's references crowd
around it more tightly than the background does. :mod:`~vdjmatch.evalue.first_hit` asks
this inside a ball whose radius is set by the query's first hit, which makes the ball a
different size for every query and for every target, so two targets of very different
reference counts are not asked the same question. Fixing ``k`` instead of the radius
asks one question everywhere.

**The estimator.** Loftsgaarden-Quesenberry: with ``k`` of ``N`` points inside a ball of
volume ``V``, the density at its centre is estimated as

.. math:: \\hat\\rho(q) = \\frac{k / N}{V(d_k(q))}

where :math:`d_k(q)` is the distance from ``q`` to its ``k``-th nearest point of that
population. The receptor metric is not Euclidean and ``V`` has no closed form in it, so
an absolute density is not available. A *ratio* of two densities **evaluated at the same
radius** needs none: take :math:`r = d_k^{e}(q)`, the radius the target's ``k``-th
neighbour sets, and count how many background points fall inside that same ``r``. Both
estimates then carry the identical :math:`V(r)` and it cancels exactly,

.. math::

    s^{\\mathrm{dens}}(q, e) = \\log_2 \\frac{\\hat\\rho_e(q)}{\\hat\\rho_0(q)}
                             = \\log_2 \\frac{k\\,N_0}{N_e\\,n_0(r)}

with :math:`N_e` the target's reference count, :math:`N_0` the background's, and
:math:`n_0(r)` the background points within ``r``. Every symbol is a count. There is no
volume, no dimension, and no constant to choose but ``k`` itself -- which is the same
neighbourhood size the clustering verb already selects, and carries the same meaning.

Read it directly: the score is the number of bits by which the target is locally denser
around this query than the background is, at the scale the target's own ``k``-th
neighbour sets. Zero bits means the target is no more crowded here than chance.

**Zero background neighbours.** :math:`n_0 = 0` would put the ratio at infinity on the
strength of one unobserved count, so the background count enters through the Jeffreys
posterior mean :math:`(n_0 + \\tfrac12)/(N_0 + 1)` -- the same ``(·+½)/(·+1)`` already used
for the binomial rates elsewhere in this package, and the reference prior for a
proportion rather than a tuned floor. The target numerator is a fixed ``k`` by
construction, not an estimate, so it takes no pseudocount.
"""
from __future__ import annotations

import numpy as np

#: Jeffreys Beta(½, ½) posterior mean for a proportion: ``(n + ½) / (N + 1)``.
JEFFREYS = 0.5


def density_ratio_bits(target_kth, background_within, *, k, n_target, n_background):
    """Bits of local density of a target over a background, per query.

    Args:
        target_kth: ``d_k`` per query against the target population. ``inf`` where the
            query has fewer than ``k`` target neighbours inside the search; those have
            no radius, so they score ``nan`` rather than a number standing in for one.
        background_within: background neighbours inside each query's own ``d_k``. Must
            be counted at that radius and no other, which is what cancels the volume.
        k: neighbourhood size, counting target points only.
        n_target: target reference count ``N_e``.
        n_background: background reference count ``N_0``.

    Returns:
        ``log2(k * N_0 / (N_e * n_0))`` per query, with ``n_0`` the Jeffreys posterior
        count. ``nan`` where the query has no ``k``-th target neighbour.
    """
    radius = np.asarray(target_kth, dtype=float)
    counts = np.asarray(background_within, dtype=float)
    if radius.shape != counts.shape:
        raise ValueError("one background count per query radius")
    if k < 1 or n_target < 1 or n_background < 1:
        raise ValueError("k and both population sizes must be positive")
    if np.any(counts < 0):
        raise ValueError("background counts must be nonnegative")
    rate = (counts + JEFFREYS) / (n_background + 1.)
    bits = np.log2((k / float(n_target)) / rate)
    return np.where(np.isfinite(radius), bits, np.nan)


def kth_distance(distances, k):
    """``d_k`` per query from ascending per-query distances; ``inf`` when short of ``k``.

    ``k`` counts points of the population searched. A query that is itself in that
    population contributes a zero-distance self-match, which the caller strips before
    this -- the same contract :func:`vdjmatch.cluster.density.k_distance_curve` states.
    """
    return np.array([d[k - 1] if np.size(d) >= k else np.inf for d in distances],
                    dtype=float)


def count_within(distances, radius):
    """Background neighbours at or inside each query's radius, ties included.

    Ties at the boundary are kept: two references at the same distance are the same
    evidence, and dropping one because of sort order would make the score depend on the
    order the search returned hits in.
    """
    radius = np.asarray(radius, dtype=float)
    if len(distances) != radius.size:
        raise ValueError("one radius per query")
    return np.array([0 if not np.isfinite(r) else int(np.searchsorted(d, r, side="right"))
                     for d, r in zip(distances, radius)], dtype=float)
