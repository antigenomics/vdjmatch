"""Reference distances for configurable full-junction and regional alignment."""

from math import inf, isnan

from seqtree import SubstitutionMatrix


def _cost(value):
    if isnan(value) or value < 0:
        raise ValueError("alignment costs must be nonnegative")
    return value


def _run_costs(sequence, gap_length, deleted_residues):
    return [
        [
            _cost(gap_length(end - start)) + (
                0 if deleted_residues is None else _cost(deleted_residues(sequence[start:end]))
            )
            for start in range(end)
        ]
        for end in range(len(sequence) + 1)
    ]


def alignment_distance(left, right, *, substitution=None, gap_length=None, deleted_residues=None):
    """Minimum global alignment cost, charging each maximal gap run once.

    The input strings are used verbatim, including any supplied junction anchors.
    The default substitution is unit mismatch cost. Supply "blosum62" for
    seqtree's BLOSUM62-derived penalty, or a callback taking two residues.
    With no gap-length function, unequal lengths return infinity and the
    default substitution gives Hamming distance. An identity gap-length
    function with unit substitutions gives Levenshtein distance.

    Gap callbacks receive the positive length and the exact affected segment,
    respectively. Both insertion and deletion use the same callbacks.
    Infinity forbids an operation. Arbitrary costs need not give a metric.
    This is a reference implementation for individual comparisons.
    """
    if substitution is None:
        def substitution(a, b):
            return int(a != b)
    elif substitution == "blosum62":
        substitution = SubstitutionMatrix.blosum62().penalty
    elif not callable(substitution):
        raise ValueError('substitution must be "blosum62" or a residue-pair callback')

    if gap_length is None:
        if deleted_residues is not None:
            raise ValueError("deleted-residue costs require a gap-length cost")
        if len(left) != len(right):
            return inf
        return sum(_cost(substitution(a, b)) for a, b in zip(left, right, strict=True))

    left_cost = _run_costs(left, gap_length, deleted_residues)
    right_cost = _run_costs(right, gap_length, deleted_residues)
    m, n = len(left), len(right)
    aligned, deleted, inserted = ([[inf] * (n + 1) for _ in range(m + 1)] for _ in range(3))
    aligned[0][0] = 0
    for i in range(m + 1):
        for j in range(n + 1):
            if i and j:
                aligned[i][j] = _cost(substitution(left[i - 1], right[j - 1])) + min(
                    aligned[i - 1][j - 1], deleted[i - 1][j - 1], inserted[i - 1][j - 1]
                )
            # A maximal gap run can only start after a different state.
            deleted[i][j] = min(
                (min(aligned[k][j], inserted[k][j]) + left_cost[i][k] for k in range(i)), default=inf
            )
            inserted[i][j] = min(
                (min(aligned[i][k], deleted[i][k]) + right_cost[j][k] for k in range(j)), default=inf
            )
    return min(aligned[m][n], deleted[m][n], inserted[m][n])


def regional_distance(regions, *, v_pairs=(), v_penalty=0):
    """Sum weighted region distances plus a penalty per declared V mismatch.

    Each region is (left sequence, right sequence, weight, alignment options).
    The caller supplies already comparable regions and V calls at the desired
    gene or allele resolution. Supply two V pairs for a genuine paired receptor.
    A zero weight skips a region. An infinite V penalty gates unequal V calls.
    """
    v_penalty = _cost(v_penalty)
    distance = sum(v_penalty for left, right in v_pairs if left != right)
    for left, right, weight, options in regions:
        if isnan(weight) or weight < 0 or weight == inf:
            raise ValueError("region weights must be finite and nonnegative")
        if weight:
            distance += weight * alignment_distance(left, right, **options)
    return distance
