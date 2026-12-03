r"""Distance turned into evidence, so that the score has one currency.

The rank score adds two things: how close the target hits are, and how much target mass
sits inside that ball against competing mass. The second is a log-odds in bits. The first
has been the raw mean distance, in substitution-cost units, and the two were added with a
coefficient of one -- a declared unit conversion rather than a derived one.

A distance is not evidence until something says what it is evidence *for*. Measure that on
the reference catalogue: bin pairs of reference receptors by distance and count how often a
pair at that distance shares its peptide-MHC target.

.. math::

   \Lambda(d) \;=\; \log_2
   \frac{\Pr(\text{same target} \mid d)}{\Pr(\text{different target} \mid d)}

Then both terms are in bits, the coefficient has nothing to multiply, and the score is a
sum of log-likelihood ratios.

**Pooling this map across targets is not conservative, it is wrong.** Measured on the
pinned catalogue: at distance twelve the pooled human TRB map reads -0.150 bits where the
median over 177 per-epitope maps is -4.002, over a range of -6.719 to +1.146. The pooled
curve represents none of its parts and under-charges distance by several bits. Estimating
per target instead trades that bias for variance, and rare targets have very little data.

The answer is neither: estimate per target and shrink each toward the pooled curve by the
amount its own uncertainty warrants. With :math:`\hat\Lambda_e(b)` the target's own
log-odds in bin :math:`b`, :math:`s^2_e(b)` its sampling variance and :math:`\tau^2(b)`
the variance *between* targets after removing sampling noise,

.. math::

   \Lambda_e(b) = w_e(b)\,\hat\Lambda_e(b) + (1-w_e(b))\,\bar\Lambda(b),
   \qquad w_e(b) = \frac{\tau^2(b)}{\tau^2(b) + s^2_e(b)} .

A target with plenty of pairs keeps its own curve; one with a handful borrows the pooled
one. There is no free parameter: :math:`\tau^2` is DerSimonian and Laird's moment
estimator, read off the spread of the estimates themselves, and :math:`w_e` is the
ordinary empirical-Bayes weight. :func:`calibrate_catalogue` performs the calibration on
the fixed reference catalogue rather than on an assay, so it does not consume the
benchmark, and it runs in the same geometry as the search it calibrates.
"""
from __future__ import annotations

from math import log

#: Jeffreys, the Beta(1/2, 1/2) posterior mean, as used throughout the rank score.
PSEUDOCOUNT = 0.5
LOG2E = 1.0 / log(2.0)


def log_odds(same, different, *, same_total=None, different_total=None):
    """``log2`` odds of sharing a target, with Jeffreys pseudocounts on both rates.

    ``same`` and ``different`` are counts per bin. The totals default to each array's own
    sum, which makes the result the log-odds within the calibration population.
    """
    import numpy as np

    same = np.asarray(same, dtype=float)
    different = np.asarray(different, dtype=float)
    if same.shape != different.shape:
        raise ValueError("same and different counts must have the same shape")
    if np.any(same < 0) or np.any(different < 0):
        raise ValueError("counts must be nonnegative")
    same_total = float(same.sum()) if same_total is None else float(same_total)
    different_total = float(different.sum()) if different_total is None else float(different_total)
    if same_total <= 0 or different_total <= 0:
        raise ValueError("calibration needs both same-target and different-target pairs")
    return (np.log2((same + PSEUDOCOUNT) / (same_total + 1))
            - np.log2((different + PSEUDOCOUNT) / (different_total + 1)))


def log_odds_variance(same, different):
    """Sampling variance of :func:`log_odds`, in bits squared, by the delta method.

    For a log ratio of two Jeffreys-smoothed counts the variance is the sum of their
    reciprocals; the totals contribute a term common to every target in a bin, which the
    shrinkage weight is invariant to, so it is left out.
    """
    import numpy as np

    same = np.asarray(same, dtype=float)
    different = np.asarray(different, dtype=float)
    return LOG2E ** 2 * (1 / (same + PSEUDOCOUNT) + 1 / (different + PSEUDOCOUNT))


def shrink(estimates, variances):
    r"""Empirical-Bayes shrinkage of per-target curves toward their pooled curve.

    ``estimates`` and ``variances`` are ``(targets, bins)``. Returns
    ``(shrunk, pooled, tau_squared, weight)``.

    The between-target variance is DerSimonian and Laird's moment estimator: under the
    hypothesis that every target follows one curve, the precision-weighted scatter
    :math:`Q` has expectation :math:`k-1` for :math:`k` targets, so whatever exceeds that
    is real between-target spread. A bin where the targets disagree no more than their own
    sampling noise explains gets :math:`\tau^2 = 0`, and the pooled curve is then the better
    estimate for every one of them.
    """
    import numpy as np

    estimates = np.atleast_2d(np.asarray(estimates, dtype=float))
    variances = np.atleast_2d(np.asarray(variances, dtype=float))
    if estimates.shape != variances.shape:
        raise ValueError("estimates and variances must have the same shape")
    if np.any(variances <= 0) or not np.isfinite(variances).all():
        raise ValueError("sampling variances must be finite and positive")
    if not np.isfinite(estimates).all():
        raise ValueError("estimates must be finite")
    targets = len(estimates)
    precision = 1 / variances
    total = precision.sum(axis=0)
    pooled = (precision * estimates).sum(axis=0) / total
    scatter = (precision * (estimates - pooled) ** 2).sum(axis=0)
    spare = total - (precision ** 2).sum(axis=0) / total
    tau_squared = (np.maximum(0.0, (scatter - (targets - 1)) / spare)
                   if targets > 1 else np.zeros(estimates.shape[1]))
    weight = tau_squared / (tau_squared + variances)
    return weight * estimates + (1 - weight) * pooled, pooled, tau_squared, weight


class DistanceEvidence:
    """A calibrated map from receptor distance to bits, one curve per target.

    ``edges`` are bin boundaries in distance units; ``curves`` is ``(targets, bins)`` in
    bits. Between bin centres the curve is interpolated linearly and outside them it is
    held constant, so the map is monotone wherever the counts are and introduces no
    parameter of its own.
    """

    __slots__ = ("edges", "centres", "curves", "targets", "pooled")

    def __init__(self, edges, curves, targets=None, pooled=None):
        import numpy as np

        self.edges = np.asarray(edges, dtype=float)
        self.curves = np.atleast_2d(np.asarray(curves, dtype=float))
        if self.edges.ndim != 1 or len(self.edges) != self.curves.shape[1] + 1:
            raise ValueError("one more bin edge than bins is required")
        if np.any(np.diff(self.edges) <= 0):
            raise ValueError("bin edges must increase")
        if not np.isfinite(self.curves).all():
            raise ValueError("a calibrated curve must be finite in every bin")
        self.centres = (self.edges[:-1] + self.edges[1:]) / 2
        self.targets = list(targets) if targets is not None else list(range(len(self.curves)))
        if len(self.targets) != len(self.curves):
            raise ValueError("one curve per target is required")
        self.pooled = (np.asarray(pooled, dtype=float) if pooled is not None
                       else self.curves.mean(axis=0))

    @classmethod
    def calibrate(cls, distances, same_target, targets, *, edges):
        """Build the shrunk per-target map from labelled reference pairs.

        ``distances`` and ``same_target`` describe reference-to-reference pairs; ``targets``
        names the target each pair was drawn for. Pairs are binned by ``edges``, counted as
        same-target or not, turned into log-odds and shrunk toward the pooled curve.
        """
        import numpy as np

        distances = np.asarray(distances, dtype=float)
        same_target = np.asarray(same_target, dtype=bool)
        targets = np.asarray(targets)
        edges = np.asarray(edges, dtype=float)
        if not (len(distances) == len(same_target) == len(targets)):
            raise ValueError("distances, labels and targets must describe the same pairs")
        if not len(distances):
            raise ValueError("calibration needs at least one reference pair")
        index = np.clip(np.digitize(distances, edges) - 1, 0, len(edges) - 2)
        names = list(dict.fromkeys(targets.tolist()))
        estimates, variances = [], []
        for name in names:
            rows = targets == name
            same = np.bincount(index[rows & same_target], minlength=len(edges) - 1)
            other = np.bincount(index[rows & ~same_target], minlength=len(edges) - 1)
            estimates.append(log_odds(same, other))
            variances.append(log_odds_variance(same, other))
        curves, pooled, _, _ = shrink(estimates, variances)
        return cls(edges, curves, names, pooled)

    def bits(self, distances, target=None):
        """Evidence in bits at each distance, for one target or for the pooled curve."""
        import numpy as np

        curve = self.pooled if target is None else self.curves[self.targets.index(target)]
        return np.interp(np.asarray(distances, dtype=float), self.centres, curve)

    def __call__(self, distances, target=None):
        return self.bits(distances, target)


#: :func:`vdjmatch.match.geometry.distance_matrix` caps its own output at 64 MiB, so the
#: query block is sized to that cap rather than to a chosen constant.
OUTPUT_CAP = 64 * 2 ** 20


def calibrate_catalogue(junctions, v_genes, targets, *, edges, **geometry):
    """Calibrate the map on the reference catalogue itself, in bounded native blocks.

    Every catalogue key is used as a query against the whole catalogue, its own row
    excluded. Pairs are attributed to the query's target, binned by ``edges`` in geometry
    units and counted; only the counts are kept, so the memory cost is targets by bins
    however large the catalogue is. ``geometry`` is passed to
    :func:`vdjmatch.match.geometry.distance_matrix` unchanged, which is what keeps the
    calibration in the same metric as the search it calibrates.
    """
    import numpy as np

    from ..match.geometry import distance_matrix

    junctions, v_genes, targets = list(junctions), list(v_genes), list(targets)
    if not (len(junctions) == len(v_genes) == len(targets)):
        raise ValueError("junctions, V genes and targets must describe the same keys")
    if len(junctions) < 2:
        raise ValueError("calibration needs at least two catalogue keys")
    edges = np.asarray(edges, dtype=float)
    if edges.ndim != 1 or len(edges) < 2 or np.any(np.diff(edges) <= 0):
        raise ValueError("at least two increasing bin edges are required")

    names = list(dict.fromkeys(targets))
    label = np.asarray([names.index(t) for t in targets])
    bins = len(edges) - 1
    same = np.zeros((len(names), bins))
    different = np.zeros((len(names), bins))
    block = max(1, OUTPUT_CAP // (4 * len(junctions)))
    for start in range(0, len(junctions), block):
        stop = min(start + block, len(junctions))
        rows = np.arange(start, stop)
        distances = np.asarray(distance_matrix(
            junctions[start:stop], junctions, v_genes[start:stop], v_genes, **geometry))
        index = np.clip(np.digitize(distances, edges) - 1, 0, bins - 1)
        shared = label[rows][:, None] == label[None, :]
        shared[np.arange(len(rows)), rows] = False  # a key is not its own neighbour
        keep = np.ones_like(shared)
        keep[np.arange(len(rows)), rows] = False
        for i, row in enumerate(rows):
            e = label[row]
            same[e] += np.bincount(index[i][shared[i]], minlength=bins)
            different[e] += np.bincount(index[i][keep[i] & ~shared[i]], minlength=bins)

    occupied = same.sum(axis=0) + different.sum(axis=0)
    if np.any(occupied == 0):
        # A bin no pair falls into holds no evidence: its Jeffreys value is an artefact of
        # the pseudocount, and holding the end of the curve constant would export it.
        empty = ", ".join(str(int(b)) for b in np.flatnonzero(occupied == 0))
        raise ValueError(f"bins {empty} hold no catalogue pair; "
                         "widen them to span the occupied distance range")
    estimates = np.stack([log_odds(s, o) for s, o in zip(same, different)])
    variances = np.stack([log_odds_variance(s, o) for s, o in zip(same, different)])
    curves, pooled, _, _ = shrink(estimates, variances)
    return DistanceEvidence(edges, curves, names, pooled)
