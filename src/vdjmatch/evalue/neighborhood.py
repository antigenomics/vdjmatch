"""Tie-inclusive distance-CDF enrichment for one fixed target and control pool."""
from __future__ import annotations


from ..config import KNN_K, NEIGHBORHOOD_ARMS

#: Base of the logarithm in the rank budget ``k = max(1, ceil(log_base N))``.
#:
#: The deployed value is ``e``, which is the one place the rank score still counts in nats
#: while everything it sums is in bits (audit item B3). ``2`` is the candidate: with a
#: calibrated distance both terms of the score are log-odds, and a budget of one rank per
#: bit of target-pool size is the matching statement. It is not a free parameter either way
#: -- it is a declared choice between two bases, and changing it changes how many ranks the
#: ladder averages, so it is measured rather than rebased silently.
RANK_BUDGET_BASE = {"nats": 2.718281828459045, "bits": 2.0}
_RANK_BUDGET = "nats"

#: Beta(1/2, 1/2) prior for within-radius proportions in the inverse-rank score.
_JEFFREYS = 0.5


def rank_budget(width, *, base=None):
    """How many ranks the inverse-rank ladder visits for a target pool of ``width`` keys."""
    import numpy as np

    if not width:
        return 0
    base = RANK_BUDGET_BASE[_RANK_BUDGET if base is None else base]
    return max(1, int(np.ceil(np.log(width) / np.log(base))))


def _mass(contributions, weights):
    width = contributions.shape[1]
    return (contributions.sum(axis=1) if weights is None else contributions @ weights) / width


def _area(distances, cutoff, weights):
    import numpy as np

    with np.errstate(over="ignore"):
        early = np.maximum(0, 1 - distances / cutoff[:, None])
    return _mass(early, weights)


def _curve(distances, cutoff, weights):
    """Normalize by the fixed pool width, including masked keys."""
    import numpy as np

    if not distances.shape[1]:
        return (np.full(len(distances), np.nan),) * 4
    visible = np.isfinite(distances)
    return (
        _area(distances, cutoff, weights),
        _mass(distances == 0, weights),
        _mass(visible & (distances > cutoff[:, None]), weights),
        _mass(~visible, weights),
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
    return _neighborhood(target, control, distance_unit, control_weights, arm=None)


def neighborhood_score(target, control, *, arm, distance_unit=1.0, control_weights=None,
                       target_weights=None, calibration=None, knn_k=KNN_K):
    """Return one combined score without calculating other arms or diagnostics.

    The inverse-rank taper preserves hard-ball similarity and tapers target
    and control enrichment mass linearly to zero two distance units outside
    each occupied radius.
    For inverse-rank, target weights change enrichment mass only. They
    leave the similarity term, radii, and fixed pool size unchanged.

    An optional user-supplied calibration callable transforms each ball's mean
    distance in the inverse-rank rule. Its output uses the unit of enrichment.
    """
    return _neighborhood_score(target, control, arm=arm, distance_unit=distance_unit,
                               control_weights=control_weights, target_weights=target_weights,
                               calibration=calibration, knn_k=knn_k)


def _neighborhood_score(target, control, *, arm, distance_unit=1.0, control_weights=None,
                        target_weights=None, ranked=None, control_bins=False, calibration=None,
                        knn_k=KNN_K, centre=None):
    if arm not in NEIGHBORHOOD_ARMS:
        raise ValueError(f"neighborhood score arm must be one of {', '.join(NEIGHBORHOOD_ARMS)}")
    distinct = arm == "inverse-rank-distinct"
    return _neighborhood(target, control, distance_unit, control_weights,
                         "inverse-rank" if distinct else arm, distinct_radii=distinct,
                         target_weights=target_weights, ranked=ranked, control_bins=control_bins,
                         calibration=calibration, knn_k=knn_k, centre=centre)


def relative_support(score, *, distance_unit=1.0):
    """Convert inverse-rank log scores to dimensionless positive relative support.

    Return NaN for nonfinite scores or exponents outside [-1074, 1024), the
    float64 range for this display. Keep the original score for comparisons.
    """
    import numpy as np

    if not np.isfinite(distance_unit) or distance_unit <= 0:
        raise ValueError("distance unit must be finite and positive")
    values = np.asarray(score, dtype=np.float64)
    with np.errstate(over="ignore", under="ignore"):
        exponent = values / distance_unit
        representable = (exponent >= -1074) & (exponent < 1024)
        return np.exp2(np.where(representable, exponent, np.nan))


def inverse_rank_neighborhood(target, control, *, distance_unit=1.0, control_weights=None, distinct_radii=False):
    """Return harmonic averages of ball similarity, enrichment and their combined score.

    Each eligible rank through ceil(log(fixed target keys)) contributes its
    tie-inclusive ball with weight 1/rank. Repeated radii contribute at each
    occupied rank. The similarity at a radius is the negative mean distance
    within the ball. The enrichment uses fixed target and control exposures.
    With distinct_radii, visit at most the same number of distinct target
    radii and weight each by its order among those radii.
    The plain rule also returns relative_support, computed from the final score.
    """
    result = _neighborhood(target, control, distance_unit, control_weights, "inverse-rank-evidence",
                           distinct_radii=distinct_radii)
    if not distinct_radii:
        result["relative_support"] = relative_support(result["score"], distance_unit=distance_unit)
    return result


# Which reduction and radius paths actually ran. The fast paths added in 1.3.2
# and 1.3.3 are gated on properties of the run (unweighted scores, native
# geometry, small integer radii), so a weighted or fractional-cost run silently
# takes the dense route and reads only as slow. Recording the path makes a
# timing measurement attributable instead of a wall-clock guess.
#
# A set of names, never a counter: score_targets runs under a ThreadPoolExecutor
# and set.add is atomic, whereas read-modify-write on a count is not.
def order_statistic_proximity(background, size, *, base=None):
    """Proximity the inverse-rank score expects from a target of ``size`` references.

    The score's similarity term is the negative mean distance inside the ball its
    ``i``-th nearest hit defines, and the ``i``-th nearest of ``N`` draws from a
    background whose distance distribution is ``F`` lands, in expectation, at
    ``F**-1(i / (N + 1))`` -- the ordinary order statistic. So a target with more
    references scores higher on that term for no reason but its size, by an amount
    this function returns and :func:`inverse_rank_shift` removes.

    ``background`` is a sample of background distances, measured once per lane as a
    property of the reference population, never of the query set or of any label.
    ``size`` is the target's reference count. The value is the same inverse-rank
    weighted mean over the same rank budget the score itself uses, so subtracting it
    from the score is exact for a query the whole budget reaches.

    Args:
        background: one-dimensional sample of finite background distances.
        size: the target's reference count ``N``.
        base: rank-budget base, as for :func:`rank_budget`.

    Returns:
        The expected proximity in the distances' own units.
    """
    import numpy as np

    sample = np.asarray(background, dtype=float)
    sample = sample[np.isfinite(sample)]
    if not sample.size or size < 1:
        return 0.
    quantiles = order_statistic_curve(sample, size, base=base)
    weights = 1. / np.arange(1, len(quantiles) + 1)
    return float((quantiles * weights).sum() / weights.sum())


def _ordered_background(background, *, sorted_already=False):
    """The lane background sorted once, so every target reads it by index.

    ``sorted_already`` lets the per-target models share one sorted copy: a catalogue
    lane declares thousands of targets and must not sort the sample for each of them.
    """
    import numpy as np

    sample = np.asarray(background, dtype=float)
    if sorted_already:
        return sample
    sample = np.sort(sample[np.isfinite(sample)])
    return sample


def _quantiles(ordered, fractions):
    """Linear-interpolation quantiles of an already-sorted sample."""
    import numpy as np

    position = np.clip(np.asarray(fractions, dtype=float), 0., 1.) * (len(ordered) - 1)
    low = np.floor(position).astype(int)
    high = np.minimum(low + 1, len(ordered) - 1)
    weight = position - low
    return ordered[low] * (1. - weight) + ordered[high] * weight


def order_statistic_curve(background, size, *, base=None, ordered=None):
    """Expected proximity at each rank of the budget, for a target of ``size`` references.

    The term being centred is the *mean* distance inside the ball the ``i``-th nearest
    hit defines, so the expectation is the mean of the first ``i`` order statistics,
    ``(1/i) * sum_j F**-1(j / (N + 1))``, not the ``i``-th one alone. One value per rank
    rather than one per target, so the correction is exact for a query the whole budget
    does not reach as well as for one it does.
    """
    import numpy as np

    sample = _ordered_background(background) if ordered is None else ordered
    budget = rank_budget(size, base=base)
    if not sample.size or size < 1:
        return np.zeros(budget)
    ranks = np.arange(1, budget + 1)
    radii = _quantiles(sample, np.minimum(ranks / (size + 1.), 1.))
    return np.cumsum(radii) / ranks


class OrderStatisticTail:
    """How surprising the ``i``-th nearest reference of a target of ``N`` is.

    Centring on the expected proximity removes the mean of the pool-size effect but not
    its spread, and an open-set search takes the largest score over thousands of
    targets, so it selects on spread. The probability statement carries both: under the
    lane background ``F``, the ``i``-th smallest of ``N`` independent draws falls at or
    below ``r`` with probability ``I_{F(r)}(i, N - i + 1)``, the regularised incomplete
    beta, and the evidence is its surprisal

        s_i = -log2 I_{F(r_i)}(i, N - i + 1)   bits.

    A single reference sitting at the background median is one bit however large the
    catalogue, and a hit a thousand-record target could not plausibly have drawn is
    many -- which is the comparison between unequal targets that a mean distance, in
    its own units, cannot make. It also puts the similarity term in the unit the
    enrichment term already uses.
    """

    def __init__(self, background, size, *, base=None, sorted_already=False, positions=None):
        import numpy as np

        self.ordered = _ordered_background(background, sorted_already=sorted_already)
        self.size = int(size)
        self.budget = rank_budget(self.size, base=base)
        # ``positions`` is shared exactly as ``ordered`` is: a catalogue lane declares
        # thousands of targets, and one array per target would be one whole copy of the
        # background sample per target.
        self._positions = plotting_positions(self.ordered) if positions is None else positions
        self._np = np

    def __len__(self):
        return self.budget

    def __call__(self, rank, radius):
        """Surprisal in bits of the ``rank``-th nearest hit landing at ``radius``."""
        np = self._np
        from scipy.special import betainc

        if not len(self.ordered) or rank > self.size:
            return np.zeros(np.shape(radius))
        # F has to be continuous for the beta tail to resolve anything: a step empirical
        # CDF gives the score at most ``len(self.ordered) + 1`` distinct values, and on a
        # view whose background sample is small -- genuinely paired references, above all
        # -- that collapses the top of the ranking into ties. The continuous version of
        # the same estimate is the linear interpolation through the order statistics at
        # the Weibull plotting positions ``j / (n + 1)``, which is where they sit because
        # ``F(x_(j)) ~ Beta(j, n-j+1)`` has mean ``j / (n + 1)`` under *any* continuous
        # ``F``. Below the smallest observation the segment runs back to the origin, since
        # a distance of zero is an exact match and has no background mass under it.
        if radius is not None and len(self._positions):
            below = np.interp(radius, self.ordered, self._positions)
            # Below the smallest observation the segment runs back to the origin: a
            # distance of zero is an exact match, with no background mass under it.
            first = self.ordered[0]
            below = np.where(np.asarray(radius) < first,
                             (np.asarray(radius) / first if first > 0 else 0.) * self._positions[0],
                             below)
        else:
            below = np.zeros(np.shape(radius))
        #
        # No floor is applied to ``below``. Clipping it at the sample's first plotting
        # position caps the surprisal at ``-log2 I_{1/(n+1)}(i, N-i+1)``, so every query
        # nearer than the whole background sample scores the same -- which is precisely
        # the queries the benchmark ranking has to separate. The interpolation already
        # states what is known below the smallest observation; the sample size travels
        # with the score and says how far that extrapolation reaches.
        probability = betainc(rank, self.size - rank + 1, np.clip(below, 0., 1.))
        return -np.log2(np.maximum(probability, np.finfo(float).tiny))


def order_statistic_spread(background, size, *, base=None, ordered=None):
    """Standard deviation of each rank's expected proximity, from the beta quantiles.

    The ``i``-th of ``N`` draws lands at ``F**-1(U)`` with ``U ~ Beta(i, N-i+1)``, whose
    mean is ``i/(N+1)`` and variance ``q(1-q)/(N+2)``. Carrying one standard deviation
    of ``U`` through ``F**-1`` gives the spread of the radius in the lane's own units,
    with no distributional assumption beyond the background sample itself.
    """
    import numpy as np

    sample = _ordered_background(background) if ordered is None else ordered
    budget = rank_budget(size, base=base)
    if not sample.size or size < 1:
        return np.ones(budget)
    ranks = np.arange(1, budget + 1)
    q = ranks / (size + 1.)
    step = np.sqrt(q * (1. - q) / (size + 2.))
    low = _quantiles(sample, np.clip(q - step, 0., 1.))
    high = _quantiles(sample, np.clip(q + step, 0., 1.))
    return np.maximum((high - low) / 2., np.finfo(float).tiny)


def inverse_rank_standardisation(background, sizes, *, base=None):
    """Per-target ``(offset, scale)`` for the standardised similarity term.

    One offset and one scale per target, both the inverse-rank weighted mean of the
    per-rank quantities, so the whole map is a positive affine transform of the frozen
    score *within* a target. Ranking inside a target -- which is all the TCRvdb and
    measured-NLV curves read -- is therefore untouched, while targets of unequal
    reference count become comparable in units of their own expected spread, which is
    what an open-set maximum over thousands of targets needs and a centred mean alone
    does not supply.
    """
    import numpy as np

    ordered = _ordered_background(background)
    out = []
    for size in sizes:
        size = int(size)
        centre = order_statistic_curve(None, size, base=base, ordered=ordered)
        spread = order_statistic_spread(None, size, base=base, ordered=ordered)
        weights = 1. / np.arange(1, len(centre) + 1)
        mass = weights.sum()
        out.append((float((centre * weights).sum() / mass),
                    float(max((spread * weights).sum() / mass, np.finfo(float).tiny))))
    return out


def plotting_positions(ordered):
    r"""Weibull plotting positions ``j / (n + 1)`` for one sorted background sample.

    These are where the order statistics sit because :math:`F(x_{(j)}) \sim
    \mathrm{Beta}(j,\,n-j+1)` has mean :math:`j/(n+1)` under *any* continuous :math:`F`,
    so interpolating through them is the continuous, unbiased reading of the empirical
    distribution function rather than its step approximation.

    One array per sample, shared by every target's tail: a catalogue lane declares
    thousands of targets and must not hold one copy of the background for each.
    """
    import numpy as np

    count = len(ordered)
    return np.arange(1, count + 1) / (count + 1.) if count else np.zeros(0)


def inverse_rank_tails(background, sizes, *, base=None):
    """One tail model per declared target, sharing one sorted background sample."""
    ordered = _ordered_background(background)
    positions = plotting_positions(ordered)
    return [OrderStatisticTail(ordered, int(size), base=base, sorted_already=True,
                               positions=positions)
            for size in sizes]


def inverse_rank_centres(background, sizes, *, base=None):
    """Per-target order-statistic proximity curves, one per target reference count.

    The background is sorted once and every target reads the same sorted sample, so a
    whole-catalogue lane with thousands of declared targets costs one sort, not one per
    target.
    """
    ordered = _ordered_background(background)
    return [order_statistic_curve(None, int(size), base=base, ordered=ordered)
            for size in sizes]


_PATHS_TAKEN = set()


def record_path(name):
    """Note that *name* was the code path taken for one block."""
    _PATHS_TAKEN.add(name)


def reset_paths_taken():
    """Forget every recorded path. Call once before a search."""
    _PATHS_TAKEN.clear()


def paths_taken():
    """The distinct reduction and radius paths recorded since the last reset."""
    return sorted(_PATHS_TAKEN)


def _integer_radius_counts(control, boundaries, limit, *, taper=False):
    """Count unweighted controls once when every used radius is a small integer."""
    import numpy as np

    rows, keys = control.shape
    if keys < 1024 or limit.max(initial=0) < 4:
        return None
    used = np.arange(boundaries.shape[1]) < limit[:, None]
    radii = np.where(used, boundaries, 0)
    maximum = radii.max()
    if maximum > 4096 or np.any(radii != np.floor(radii)):
        return None
    width = int(maximum) + (3 if taper else 2)
    if width > keys:
        return None
    # The final bin includes positive infinity and lies outside the last
    # nonzero contribution. Hard counts accept noninteger control distances.
    capped = np.minimum(control, width - 1, order="C")
    if taper:
        packed = capped.astype(np.intp)
        if np.any(capped != packed):
            return None
    else:
        packed = np.ceil(capped, out=capped).astype(np.intp)
    packed += width * np.arange(rows)[:, None]
    counts = np.bincount(packed.ravel(), minlength=rows * width).reshape(rows, width)
    cumulative = counts.cumsum(axis=1)
    indices = radii.astype(np.intp)
    inclusive = np.take_along_axis(cumulative, indices, axis=1)
    if taper:
        return inclusive + .5 * np.take_along_axis(counts, indices + 1, axis=1)
    return inclusive


def _tapered_count(distances, radius, unit, weights=None):
    import numpy as np

    contribution = np.subtract(radius, distances)
    # The upper clip gives the same unit contribution as clamping the excess
    # to zero before scaling. Subtracting in this order negates each excess.
    if unit != 1:
        with np.errstate(over="ignore"):
            contribution /= unit
    contribution *= .5
    contribution += 1
    np.clip(contribution, 0, 1, out=contribution)
    return contribution.sum(axis=1) if weights is None else contribution @ weights


def _inverse_rank(target, control, eligible_counts, unit, weights, diagnostics, distinct_radii, *,
                  shell=False, taper=False, target_weights=None, ranked=None, control_bins=False,
                  calibration=None, centre=None):
    import numpy as np

    width, other_width = target.shape[1], control.shape[1]
    k = rank_budget(width)
    limit = None if ranked is not None else np.minimum(eligible_counts, k)
    ranks = np.arange(min(k, width))
    if ranked is not None:
        boundaries = ranked[:, :, 0]
        limit = np.isfinite(boundaries).sum(axis=1)
    elif distinct_radii and len(ranks):
        ordered = np.sort(target, axis=1)
        starts = np.isfinite(ordered)
        starts[:, 1:] &= ordered[:, 1:] != ordered[:, :-1]
        indices = np.cumsum(starts, axis=1)
        limit = np.minimum(indices[:, -1], k)
        rows, columns = np.nonzero(starts & (indices <= k))
        boundaries = np.full((len(target), len(ranks)), np.inf)
        boundaries[rows, indices[rows, columns] - 1] = ordered[rows, columns]
    else:
        boundaries = np.partition(target, ranks, axis=1)[:, :len(ranks)] if len(ranks) else target
    visible = np.isfinite(target)
    control_counts = None
    if not control_bins and weights is None and len(ranks):
        if taper and unit == 1:
            control_counts = _integer_radius_counts(control, boundaries, limit, taper=True)
        elif not taper:
            control_counts = _integer_radius_counts(control, boundaries, limit)
    if control_bins:
        record_path("radius:control-bins")
    elif control_counts is not None:
        record_path("radius:integer-counts")
    else:
        record_path("radius:dense-scan")
    if control_counts is None and not taper and not control_bins:
        control_visible = np.isfinite(control)

    def aggregate_rows():
        for i in ranks:
            valid = limit > i
            if not valid.any():
                break
            radius = boundaries[:, i, None]
            own = visible & (target <= radius)
            hits = own.sum(axis=1)
            mean = np.where(own, target, 0).sum(axis=1) / np.maximum(1, hits)
            if other_width:
                if target_weights is not None:
                    hits = np.einsum("ij,j->i", own, target_weights)
                if taper:
                    finite_radius = np.where(valid[:, None], radius, 0)
                    hits = _tapered_count(target, finite_radius, unit)
                    competitors = (_tapered_count(control, finite_radius, unit, weights)
                                   if control_counts is None else control_counts[:, i])
                elif control_counts is None:
                    within = control <= i if control_bins else control_visible & (control <= radius)
                    if weights is None:
                        competitors = within.sum(axis=1)
                    elif target_weights is not None:
                        competitors = np.einsum("ij,j->i", within, weights)
                    else:
                        competitors = within @ weights
                else:
                    competitors = control_counts[:, i]
            else:
                competitors = None
            yield valid, boundaries[:, i], hits, mean, competitors

    return _combine_inverse_rank(len(target), width, other_width, unit, diagnostics, limit, shell,
                                 aggregate_rows(), calibration, centre)


def _combine_inverse_rank(rows, width, other_width, unit, diagnostics, limit, shell, aggregate_rows,
                          calibration=None, centre=None):
    import numpy as np

    # Without a calibration the similarity term is the raw negative mean distance, in
    # substitution-cost units, added to an enrichment in bits through the declared
    # coefficient. With one, both terms are log-odds and nothing converts between them.
    proximity = (lambda mean: -mean) if calibration is None else calibration

    total = np.zeros(rows)
    mass = np.zeros(rows)
    if diagnostics:
        similarity = np.zeros(rows)
        enrichment = np.zeros(rows)
    if shell:
        previous_radius = None
        previous_hits = previous_competitors = 0
        shell_evidence = np.zeros(rows)
    for rank, (valid, radius, hits, mean, competitors) in enumerate(aggregate_rows, 1):
        if other_width:
            if shell:
                # Differencing inclusive ball counts counts the new shell, with
                # all boundary ties. Reuse its evidence at repeated key ranks.
                new_radius = valid if previous_radius is None else valid & (radius != previous_radius)
                target_mass = hits - previous_hits
                control_mass = np.maximum(competitors - previous_competitors, 0)
                shell_evidence[new_radius] = (
                    np.log2((target_mass[new_radius] + _JEFFREYS) / (width + 1))
                    - np.log2((control_mass[new_radius] + _JEFFREYS) / (other_width + 1))
                )
                previous_hits, previous_competitors = hits, competitors
                previous_radius = radius
                evidence = shell_evidence
            else:
                evidence = np.log2((hits + _JEFFREYS) / (width + 1)) - np.log2((competitors + _JEFFREYS) / (other_width + 1))
        else:
            evidence = np.zeros(rows)
        if callable(centre):
            # The surprisal form replaces the raw proximity outright: it already states
            # how unlikely this radius is for a target of this size, in bits.
            close = centre(rank, radius[valid])
        else:
            close = proximity(mean[valid])
            if centre is not None and rank <= len(centre):
                # The proximity a target of this reference count yields at this rank
                # under the lane background, removed so that targets of unequal size are
                # compared on what their references do rather than on how many there are.
                close = close + centre[rank - 1]
        total[valid] += (close + unit * evidence[valid]) / rank
        mass[valid] += 1 / rank
        if diagnostics:
            similarity[valid] += close / rank
            enrichment[valid] += evidence[valid] / rank
    score = np.divide(total, mass, out=np.full(rows, -np.inf), where=mass > 0)
    if not diagnostics:
        return score
    return dict(
        score=score, used_ranks=limit,
        similarity=np.divide(similarity, mass, out=np.full(rows, np.nan), where=mass > 0),
        log2_enrichment=np.divide(enrichment, mass, out=np.full(rows, np.nan), where=mass > 0),
    )


def _ranked_neighborhood_score(aggregates, width, other_width, arm, *, target=None,
                               calibration=None, centre=None):
    """Combine native inclusive ball aggregates using the existing rank score.

    ``calibration`` maps a ball's mean distance to bits, exactly as on the dense path.
    Both paths funnel through :func:`_combine_inverse_rank`, so the calibrated score does
    not depend on which reduction the run happened to take.
    """
    import numpy as np

    visible = np.isfinite(target) if target is not None else None

    def aggregate_rows():
        for radius, count, distance_sum, own, other in aggregates.transpose(1, 2, 0):
            valid = np.isfinite(radius)
            if not valid.any():
                break
            if target is not None:
                within = visible & (target <= radius[:, None])
                distance_sum = np.where(within, target, 0).sum(axis=1)
            yield valid, radius, own, distance_sum / np.maximum(1, count), other

    return _combine_inverse_rank(len(aggregates), width, other_width, 1.0, False, None,
                                 arm == "inverse-rank-shell", aggregate_rows(), calibration, centre)


def _neighborhood(target, control, distance_unit, control_weights, arm, *, distinct_radii=False,
                  target_weights=None, ranked=None, control_bins=False, calibration=None,
                  knn_k=KNN_K, centre=None):
    import numpy as np

    target = np.asarray(target, dtype=float)
    control = np.asarray(control, dtype=None if control_bins else float)
    if target.ndim != 2 or control.ndim != 2 or len(target) != len(control):
        raise ValueError("aligned query-by-key distance matrices required")
    validated = (target,) if control_bins else (target, control)
    if ranked is None and any(np.isnan(values).any() or np.any(values < 0) for values in validated):
        raise ValueError("distances must be nonnegative or positive infinity")
    if not np.isfinite(distance_unit) or distance_unit <= 0:
        raise ValueError("distance unit must be finite and positive")
    if calibration is not None:
        if not arm or not arm.startswith("inverse-rank"):
            raise ValueError("a calibrated distance requires an inverse-rank arm")
        if distance_unit != 1.0:
            # Both terms are already in bits, so there is nothing for the coefficient to
            # convert; a value other than one would silently reweight one log-odds
            # against the other.
            raise ValueError("a calibrated distance fixes the distance unit at one")

    n, m = target.shape[1], control.shape[1]
    if target_weights is not None:
        if arm != "inverse-rank":
            raise ValueError("target weights require inverse-rank enrichment")
        target_weights = np.asarray(target_weights, dtype=float)
        if (target_weights.shape != (n,) or not np.isfinite(target_weights).all()
                or np.any(target_weights <= 0)):
            raise ValueError("one finite positive weight per target key required")
        if n:
            target_weights = target_weights / target_weights.max()
            target_weights = target_weights / target_weights.mean()
    weights = None
    if control_weights is not None:
        raw = np.asarray(control_weights, dtype=float)
        if raw.shape != (m,) or not np.isfinite(raw).all() or np.any(raw < 0):
            raise ValueError("one finite nonnegative weight per control key required")
        maximum = raw.max(initial=0)
        if maximum:
            relative = raw / maximum
            weights = relative / relative.mean()

    eligible_counts = None if ranked is not None else np.isfinite(target).sum(axis=1)
    if arm == "order-statistic":
        # Both terms are already log-odds in bits, so there is no coefficient to set:
        # forcing the unit to one is what makes the sum a likelihood ratio rather than a
        # weighted mixture of a distance and an enrichment.
        distance_unit = 1.0
    if arm in ("inverse-rank", "inverse-rank-evidence", "inverse-rank-shell",
               "inverse-rank-taper", "order-statistic"):
        return _inverse_rank(target, control, eligible_counts, distance_unit, weights,
                             arm == "inverse-rank-evidence", distinct_radii,
                             shell=arm == "inverse-rank-shell", taper=arm == "inverse-rank-taper",
                             target_weights=target_weights, ranked=ranked, control_bins=control_bins,
                             calibration=calibration, centre=centre)
    supported = eligible_counts > 0
    if arm == "knn-density":
        # One question everywhere: fix the neighbourhood size and let the radius move,
        # rather than fixing a hit-defined ball whose size differs per query and per
        # target. Both densities are read at the same radius, so the metric volume
        # cancels and nothing but counts enters the score. See `evalue.knn_density`.
        from .knn_density import count_within, density_ratio_bits, kth_distance
        record_path("radius:knn-density")
        if not n or not m:
            return np.full(len(target), np.nan)
        rows = [np.sort(row[np.isfinite(row)]) for row in target]
        radius = kth_distance(rows, knn_k)
        background = count_within([np.sort(row[np.isfinite(row)]) for row in control], radius)
        return density_ratio_bits(radius, background, k=knn_k, n_target=n, n_background=m)
    # The hard and early arms take a single kth-distance cutoff rather than the
    # rank ladder, so they never reach the integer-radius counter.
    record_path("radius:kth-cutoff")
    diagnostics = arm is None
    fields = ("hard", "early") if diagnostics else (arm,)
    if diagnostics:
        result = dict(supported=supported, enrichment_available=supported & (m > 0),
                      target_neighbors=np.zeros(len(target), dtype=int))
        for field in ("nearest_distance", "second_distance", "kth_distance", "cutoff", "similarity",
                      "log2_enrichment", "hard_log2_enrichment"):
            result[field] = np.full(len(target), np.nan)
        for field in fields:
            result[f"{field}_score"] = np.full(len(target), -np.inf)
        for side in ("target", "control"):
            for field in ("area", "zero_mass", "unreached_mass", "masked_mass"):
                result[f"{side}_{field}"] = np.full(len(target), np.nan)
    else:
        result = {f"{arm}_score": np.full(len(target), -np.inf)}
    if not supported.any():
        return result if diagnostics else result[f"{arm}_score"]

    own = target[supported]
    order = np.minimum(eligible_counts[supported], rank_budget(n)) - 1
    ranks = np.unique(np.r_[order, 0, min(1, n - 1)])
    partitioned = np.partition(own, ranks, axis=1)
    kth = partitioned[np.arange(len(order)), order]
    nearest = partitioned[:, 0].copy()
    if diagnostics:
        result["nearest_distance"][supported] = nearest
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
    similarity = -nearest / 2 - mean / 2
    other = control[supported]
    if diagnostics:
        result["kth_distance"][supported] = kth
        result["cutoff"][supported] = cutoff
        result["target_neighbors"][supported] = count
        result["similarity"][supported] = similarity
        for side, distances, pool_weights in (("target", own, None), ("control", other, weights)):
            curve = _curve(distances, cutoff, pool_weights)
            for field, values in zip(("area", "zero_mass", "unreached_mass", "masked_mass"), curve, strict=True):
                result[f"{side}_{field}"][supported] = values
    hard = early = 0
    if m:
        def contrast(target_mass, control_mass):
            target_rate = (target_mass + _JEFFREYS) / (n + 1)
            control_rate = (control_mass + _JEFFREYS) / (m + 1)
            return np.log2(target_rate) - np.log2(control_rate)

        if "hard" in fields:
            within = other <= kth[:, None]
            control_mass = within.sum(axis=1) if weights is None else within @ weights
            hard = contrast(count, control_mass)
        if "early" in fields:
            target_area = result["target_area"][supported] if diagnostics else _area(own, cutoff, None)
            control_area = result["control_area"][supported] if diagnostics else _area(other, cutoff, weights)
            early = contrast(target_area * n, control_area * m)
    if diagnostics:
        result["hard_log2_enrichment"][supported] = hard
        result["log2_enrichment"][supported] = early
    for field, enrichment in (("hard", hard), ("early", early)):
        if field in fields:
            result[f"{field}_score"][supported] = similarity + distance_unit * enrichment
    return result if diagnostics else result[f"{arm}_score"]
