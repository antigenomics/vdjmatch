"""Kneedle distance curves and reference radius regularization."""

import numpy as np


def _kneedle_difference(distances):
    """Sorted curve and its convex difference ``x - y`` in the unit square, or None.

    The one place this package normalises a distance curve for Kneedle.
    :func:`kneedle_radius` takes its local maxima and :func:`kneedle_strength` its
    maximum; both read the same array so they cannot disagree about the curve.
    """
    values = np.asarray(distances, dtype=float)
    if values.ndim != 1 or not np.isfinite(values).all() or np.any(values < 0):
        raise ValueError('nearest distances must be a finite nonnegative vector')
    if len(values) < 3 or np.ptp(values) == 0:
        return None
    values = np.sort(values)
    return values, np.linspace(0, 1, len(values)) - (values-values[0])/np.ptp(values)


def kneedle_strength(distances):
    """Maximum deviation of the curve below its chord, in [0, 1]; 0.0 for a straight line.

    Kneedle's difference curve carries its own confidence: ``max(x - y)`` is exactly
    zero for a line and rises with how sharp the corner is, so "there is no knee" is
    reported by the same number that locates one. A knee selected from a near-straight
    curve is the argmax of numerical noise, and on an increasing curve that lands near
    the right-hand end -- which is where the search radius truncated it, not a feature
    of the data.

    Measured on the twelve VDJdb clustering lanes at ``minPts = 4`` and search radius
    24: ten lanes deviate 0.069 to 0.182, while human TRB class II deviates 0.007 and
    selects 23.175, and mouse paired class II deviates 0.012 and selects 22.109 -- both
    within 4% of the search cap, which merges the population into one cluster. The
    separation between the two groups is a factor of six, so the boundary is not tuned.

    The same guard, with the same justification, is ``vdjdb.motifs.tcremp.knee``'s
    ``strength``; see antigenomics/arda#171 on giving this one owner.
    """
    prepared = _kneedle_difference(distances)
    return 0. if prepared is None else float(np.max(prepared[1]))


def kneedle_radius(distances):
    """Strongest confirmed knee of sorted nearest distances, or None.

    Offline Kneedle on an increasing distance curve: unit-square normalization,
    convex-curve difference x-y, local maxima and fixed sensitivity S=1. The
    observed monotone curve is used without smoothing or fitted parameters.
    Multiplying all distances by c>0 multiplies the returned radius by c.
    Flat/linear/short curves have no boundary; endpoints cannot be knees.

    This locates a knee; it does not say whether the curve has one. Pair it with
    :func:`kneedle_strength` wherever a curve may be near-straight.
    """
    from scipy.signal import find_peaks

    prepared = _kneedle_difference(distances)
    if prepared is None:
        return None
    values, difference = prepared
    peaks = find_peaks(difference)[0]
    minima = find_peaks(-difference)[0]
    step = 1/(len(values)-1)
    for peak in sorted(peaks, key=lambda i: difference[i], reverse=True):
        if difference[peak] <= 8*np.finfo(float).eps:
            continue
        following = minima[minima > peak]
        end = int(following[0]) if len(following) else len(values)-1
        if np.any(difference[peak+1:end+1] < difference[peak]-step):
            return float(values[peak])
    return None


def regularize_reference_radii(radii, nearest_distances, *, factor=.5):
    """Floor knees within one species/locus/geometry; leave absent knees absent.

    Use factor times the median positive knee, falling back to positive nearest
    distances when all knees are zero. Both scales transform with distance units.
    Without any positive scale a zero knee is unavailable, never an exact-only ball.
    """
    raw = np.asarray(radii, dtype=float)
    distances = np.asarray(nearest_distances, dtype=float)
    if (raw.ndim != 1 or distances.ndim != 1 or np.isinf(raw).any()
            or np.isinf(distances).any() or np.any(raw < 0) or np.any(distances < 0)
            or not np.isfinite(factor) or factor <= 0):
        raise ValueError('nonnegative vectors and a finite positive knee floor factor required')
    positive = raw[np.isfinite(raw) & (raw > 0)]
    source = 'positive_knee_median'
    if not len(positive):
        positive = distances[np.isfinite(distances) & (distances > 0)]
        source = 'positive_nearest_median'
    if not len(positive):
        return np.full_like(raw, np.nan), None, 'no_positive_scale'
    floor = float(factor*np.median(positive))
    if not np.isfinite(floor) or floor <= 0:
        raise ValueError('knee floor must be finite and positive')
    return np.maximum(raw, floor), floor, source
