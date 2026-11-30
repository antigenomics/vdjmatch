"""Native unit-edit matrices and reference distances for configurable alignment."""

from collections import defaultdict
from math import inf, isfinite, isnan
from operator import index

from seqtree import SubstitutionMatrix


def native_affine_cdr3_options(native_gap):
    """Match the clipped native mean substitution and one-residue gap costs."""
    matrix = SubstitutionMatrix.blosum62()
    alphabet = "ACDEFGHIKLMNPQRSTVWY"
    pairs = [(left, right) for left in alphabet for right in alphabet if left != right]
    scale = sum(max(0, min(4, 4 - matrix.similarity(left, right))) for left, right in pairs)
    scale /= sum(matrix.penalty(left, right) for left, right in pairs)
    diagonal = sum(matrix.similarity(residue, residue) for residue in alphabet) / len(alphabet)
    gap = round((native_gap / scale - diagonal) / 2)
    if gap <= 0:
        raise ValueError("native gap must resolve to a positive affine magnitude")
    return dict(gap_open=gap, gap_extend=gap, weight=3 * scale)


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


def junction_distance_matrix(queries, references, *, method="hamming", query_v=None, reference_v=None,
                             v_penalty=0, threads=0):
    """Dense query-by-reference unit distances on complete junctions.

    Junctions are case-sensitive ASCII strings. Hamming is infinite across
    unequal lengths. Levenshtein uses unit substitutions, insertions and
    deletions. Optional V axes contain calls resolved at the caller's chosen
    resolution. Each mismatch adds the declared penalty, or excludes the
    pair if the penalty is infinite.

    Seqtree handles each supported batch natively. For Hamming, one batch
    is sent for each shared sequence length. Callers should bound their
    query block size for large catalogues.
    """
    import numpy as np
    from seqtree.distance import hamming_matrix, levenshtein_matrix
    from vdjtools.cores import kernel_threads

    if method not in ("hamming", "levenshtein"):
        raise ValueError("junction method must be hamming or levenshtein")
    if isinstance(queries, str) or isinstance(references, str):
        raise ValueError("supply collections of ASCII junction strings")
    queries, references = list(queries), list(references)
    if any(not isinstance(value, str) or not value.isascii()
           for values in (queries, references) for value in values):
        raise ValueError("junctions must be ASCII strings")
    shape = len(queries), len(references)
    v_penalty = _cost(v_penalty)
    if query_v is not None or reference_v is not None or v_penalty:
        query_v, reference_v = (np.asarray(axis, dtype=object) for axis in (query_v, reference_v))
        if query_v.shape != (shape[0],) or reference_v.shape != (shape[1],):
            raise ValueError("both V call axes must match the junction rows and columns")
    threads = kernel_threads(threads)
    if not all(shape):
        return np.empty(shape, dtype=float)
    if method == "levenshtein":
        distances = np.asarray(levenshtein_matrix(queries, references, threads=threads), dtype=float)
    else:
        row_groups, column_groups = defaultdict(list), defaultdict(list)
        for i, value in enumerate(queries):
            row_groups[len(value)].append(i)
        for j, value in enumerate(references):
            column_groups[len(value)].append(j)
        distances = np.full(shape, np.inf)
        for length in row_groups.keys() & column_groups.keys():
            rows, columns = row_groups[length], column_groups[length]
            group = hamming_matrix([queries[i] for i in rows], [references[j] for j in columns], threads=threads)
            distances[np.ix_(rows, columns)] = np.asarray(group)
    if v_penalty:
        np.add(distances, v_penalty, out=distances, where=np.not_equal.outer(query_v, reference_v))
    return distances


def affine_blosum62_distance_matrix(queries, references, *, gap_open=11, gap_extend=1, weight=1, threads=0):
    """Batch weighted BLOSUM62 penalty distances for one ungapped region.

    Inputs are canonical uppercase amino-acid sequences. Each insertion or
    deletion run of length L costs twice the supplied affine gap magnitude
    (open + (L - 1) * extend), plus the sum of the BLOSUM62 diagonal scores
    of the residues in that run. Residue-pair costs use the BLOSUM62 Gram
    transform. The native global similarity transform gives this exact cost
    because the canonical BLOSUM62 self optimum aligns every residue to
    itself. Apply the real-valued region weight after the native batch.
    """
    import numpy as np
    from seqtree.pairwise import dist_matrix
    from vdjtools.cores import kernel_threads

    if not isfinite(weight) or weight < 0:
        raise ValueError("region weight must be finite and nonnegative")
    gap_open, gap_extend = index(gap_open), index(gap_extend)
    if min(gap_open, gap_extend) < 0:
        raise ValueError("gap magnitudes must be nonnegative")
    if isinstance(queries, str) or isinstance(references, str):
        raise ValueError("supply collections of canonical amino-acid sequences")
    queries, references = list(queries), list(references)
    canonical = frozenset("ACDEFGHIKLMNPQRSTVWY")
    if any(not isinstance(sequence, str) or not canonical.issuperset(sequence)
           for axis in (queries, references) for sequence in axis):
        raise ValueError("regions must contain only canonical uppercase amino acids")
    threads = kernel_threads(threads)
    if not weight or not queries or not references:
        return np.zeros((len(queries), len(references)), dtype=float)
    distances = np.asarray(
        dist_matrix(queries, references, SubstitutionMatrix.blosum62(), mode="global",
                    gap_open=gap_open, gap_extend=gap_extend, threads=threads),
        dtype=float,
    )
    with np.errstate(over="raise"):
        distances *= weight
    return distances
