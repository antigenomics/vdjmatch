"""Tie-inclusive distance-CDF enrichment for one fixed target and control pool."""
from __future__ import annotations


def _curve(distances, cutoff, weights):
    """Normalize by the fixed pool width, including masked keys."""
    import numpy as np

    width = distances.shape[1]
    if not width:
        return (np.full(len(distances), np.nan),) * 4
    visible = np.isfinite(distances)

    def mass(contributions):
        if weights is None:
            return contributions.sum(axis=1) / width
        return (contributions @ weights) / width

    with np.errstate(over="ignore"):
        early = np.maximum(0, 1 - distances / cutoff[:, None])
    return (
        mass(early),
        mass(distances == 0),
        mass(visible & (distances > cutoff[:, None])),
        mass(~visible),
    )


def neighborhood_curve(target, control, *, distance_unit=1.0, control_weights=None):
    """Return similarity and early-accumulation evidence per query.

    Rows are aligned queries. Columns are fixed target or compatible control
    keys. Use positive infinity for ineligible hits to keep their original
    exposures. Use the kth eligible target distance with
    k = max(1, ceil(log(target width))), capped by that query's hit count.
    The uniform neighborhood mean includes all ties at the kth distance.
    Similarity is minus the average of that mean and nearest distance.
    The first and second key distances retain ties and are NaN when the
    corresponding eligible key is absent.

    The normalized CDF area through the kth distance plus one declared
    distance unit equals the mean of max(0, 1 - distance / cutoff).
    Control weights, when supplied, are scaled to average one across the
    original control pool. All-zero weights fall back to equal weights.
    The log2 area ratio adds a half-key pseudocount on each side. The
    hard-ball contrast uses the same pseudocount and fixed exposures at
    the inclusive kth distance. Each combined score adds one distance unit
    per bit of enrichment to similarity. Unsupported combined scores are
    negative infinity, suitable for comparing all target candidates. Zero mass,
    unmasked mass strictly beyond the cutoff, and masked mass are reported
    as fractions of original exposure. Zero distance need not mean identity.

    With no control keys, enrichment is neutral and marked unavailable.
    Unsupported target rows retain NaN evidence. The area contrast is
    catalogue evidence. Complete-decision E-values require a matched null.
    """
    import numpy as np

    target, control = (np.asarray(values, dtype=float) for values in (target, control))
    if target.ndim != 2 or control.ndim != 2 or len(target) != len(control):
        raise ValueError("aligned query-by-key distance matrices required")
    if any(np.isnan(values).any() or np.any(values < 0) for values in (target, control)):
        raise ValueError("distances must be nonnegative or positive infinity")
    if not np.isfinite(distance_unit) or distance_unit <= 0:
        raise ValueError("distance unit must be finite and positive")

    n, m = target.shape[1], control.shape[1]
    weights = None
    if control_weights is not None:
        raw = np.asarray(control_weights, dtype=float)
        if raw.shape != (m,) or not np.isfinite(raw).all() or np.any(raw < 0):
            raise ValueError("one finite nonnegative weight per control key required")
        maximum = raw.max(initial=0)
        if maximum:
            relative = raw / maximum
            weights = relative / relative.mean()

    eligible_counts = np.isfinite(target).sum(axis=1)
    supported = eligible_counts > 0
    result = dict(supported=supported, enrichment_available=supported & (m > 0),
                  target_neighbors=np.zeros(len(target), dtype=int))
    for field in ("nearest_distance", "second_distance", "kth_distance", "cutoff", "similarity",
                  "log2_enrichment", "hard_log2_enrichment"):
        result[field] = np.full(len(target), np.nan)
    for field in ("hard_score", "early_score"):
        result[field] = np.full(len(target), -np.inf)
    for side in ("target", "control"):
        for field in ("area", "zero_mass", "unreached_mass", "masked_mass"):
            result[f"{side}_{field}"] = np.full(len(target), np.nan)
    if not supported.any():
        return result

    own = target[supported]
    order = np.minimum(eligible_counts[supported], max(1, int(np.ceil(np.log(n))))) - 1
    ranks = np.unique(np.r_[order, 0, min(1, n - 1)])
    partitioned = np.partition(own, ranks, axis=1)
    kth = partitioned[np.arange(len(order)), order]
    result["nearest_distance"][supported] = partitioned[:, 0]
    if n > 1:
        second = partitioned[:, 1].copy()
        second[~np.isfinite(second)] = np.nan
        result["second_distance"][supported] = second
    del partitioned
    with np.errstate(over="ignore"):
        cutoff = kth + distance_unit
    if not np.isfinite(cutoff).all() or np.any(cutoff <= kth):
        raise ValueError("distance unit must give a representably larger finite cutoff")
    inside = own <= kth[:, None]
    count = inside.sum(axis=1)
    mean = own.sum(axis=1, where=inside) / count
    result["kth_distance"][supported] = kth
    result["cutoff"][supported] = cutoff
    result["target_neighbors"][supported] = count
    result["similarity"][supported] = -result["nearest_distance"][supported] / 2 - mean / 2

    other = control[supported]
    target_curve = _curve(own, cutoff, None)
    control_curve = _curve(other, cutoff, weights)
    for side, curve in (("target", target_curve), ("control", control_curve)):
        for field, values in zip(("area", "zero_mass", "unreached_mass", "masked_mass"), curve, strict=True):
            result[f"{side}_{field}"][supported] = values
    hard = early = 0
    if m:
        def contrast(target_mass, control_mass):
            target_rate = (target_mass + .5) / (n + 1)
            control_rate = (control_mass + .5) / (m + 1)
            return np.log2(target_rate) - np.log2(control_rate)

        within = other <= kth[:, None]
        control_mass = within.sum(axis=1) if weights is None else within @ weights
        hard = contrast(count, control_mass)
        early = contrast(target_curve[0] * n, control_curve[0] * m)
    similarity = result["similarity"][supported]
    result["hard_log2_enrichment"][supported] = hard
    result["log2_enrichment"][supported] = early
    result["hard_score"][supported] = similarity + distance_unit * hard
    result["early_score"][supported] = similarity + distance_unit * early
    return result
