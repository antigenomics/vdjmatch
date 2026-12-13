"""TCR substitution scoring: load the bundled VDJAM matrix into a seqtree SubstitutionMatrix.

``vdjam.txt`` is a 20x20 amino-acid *similarity* table (log-odds; higher = more interchangeable
without changing specificity). Native similarity scores retain the scaled source entries.
The edit index and integer replay use rounded penalties. Specificity scoring retains
the original precision and uses a separate BLOSUM62 table for germline positions.
"""
from __future__ import annotations

import os
from importlib import resources

from typing import TYPE_CHECKING

if TYPE_CHECKING:
    import numpy as np

from seqtree import SubstitutionMatrix, amino_acids

DEFAULT_SCALE = 100  # float similarity -> integer grid
STANDARD_RESIDUES = "ACDEFGHIKLMNPQRSTVWY"


def _vdjam_path() -> os.PathLike:
    return resources.files("vdjmatch.resources") / "vdjam.txt"


def _read_vdjam(path):
    sim: dict[tuple[str, str], float] = {}
    with open(path or _vdjam_path()) as fh:
        next(fh)  # header: aa.1 aa.2 score
        for line in fh:
            a, b, s = line.split()
            sim[a, b] = float(s)
    return sim


def load_vdjam_penalties(path=None) -> np.ndarray:
    """Canonical float64 VDJAM penalties in STANDARD_RESIDUES order and native centi-units.

    Apply the Gram formula to the original empirical similarities, then convert
    to the units used by the alignment. The indexed scorer rounds the resulting
    penalties after applying the cysteine ceiling.
    """
    sim = _read_vdjam(path)
    return _empirical_costs(sim, STANDARD_RESIDUES, DEFAULT_SCALE)


def _empirical_costs(sim, residues, scale):
    import numpy as np

    matrix = np.array([[sim[a, b] for b in residues] for a in residues])
    diagonal = matrix.diagonal()
    costs = (diagonal[:, None] + diagonal[None, :] - 2 * matrix) * scale
    if "C" in residues and len(residues) > 2:
        cysteine_ceiling(costs, residues)
    if not np.isfinite(costs).all() or not np.array_equal(costs, costs.T) or np.any(costs < 0):
        raise ValueError("the empirical VDJAM table must give finite symmetric nonnegative penalties")
    return costs


def ceiling(costs) -> float:
    """The table's maximum substitution cost: the distance unit the whole geometry uses."""
    import numpy as np

    off = ~np.eye(len(costs), dtype=bool)
    return float(costs[off].max())


def cysteine_ceiling(costs, residues=STANDARD_RESIDUES):
    """Charge every cysteine substitution the table's ceiling.

    Cysteine is not a CDR3 residue. The loop carries the conserved Cys104 anchor and
    essentially nothing else, so an internal cysteine is undefined rather than rare, and a
    free thiol inside the loop breaks it. Exchanging one for any residue -- or any residue
    for one -- is therefore never conservative, whatever the codon table says about the
    pair. The ceiling is the largest substitution between two residues that do occur, so
    this adds no new constant and leaves the unit a measured quantity.
    """
    import numpy as np

    c = residues.index("C")
    others = [i for i in range(len(residues)) if i != c]
    block = costs[np.ix_(others, others)]
    top = block[~np.eye(len(others), dtype=bool)].max()
    costs[c, :] = top
    costs[:, c] = top
    costs[c, c] = 0.0
    return costs


def _full_vdjam_costs(real):
    """Expand canonical residue penalties to the indexed alphabet and round once."""
    import numpy as np

    symbols = amino_acids()
    costs = np.full((len(symbols), len(symbols)), round(ceiling(real)), dtype=np.int32)
    index = [symbols.index(a) for a in STANDARD_RESIDUES]
    costs[np.ix_(index, index)] = np.rint(real).astype(np.int32)
    np.fill_diagonal(costs, 0)
    return costs


def load_vdjam(path: str | os.PathLike | None = None, scale: int = DEFAULT_SCALE) -> SubstitutionMatrix:
    """Build a seqtree ``SubstitutionMatrix`` from a VDJAM-format similarity table.

    Args:
        path: VDJAM ``aa.1 aa.2 score`` TSV (default: bundled ``vdjam.txt``).
        scale: integer scale factor applied to the float similarities.
    """
    sim = _read_vdjam(path)
    diag = [v for (a, b), v in sim.items() if a == b]
    lo = round(scale * min(sim.values()))
    hi = round(scale * (sum(diag) / len(diag)))  # mean self-similarity for neutral fill

    order = amino_acids()
    n = len(order)
    # neutral default: dominant diagonal so derived substitution penalties stay non-negative
    grid = [[lo for _ in range(n)] for _ in range(n)]
    for i in range(n):
        grid[i][i] = hi
    for i, a in enumerate(order):
        for k, b in enumerate(order):
            if (a, b) in sim:
                grid[i][k] = round(scale * sim[(a, b)])
    matrix = SubstitutionMatrix.from_similarity(grid)
    # Older custom files may give only part of the alphabet. Keep the same neutral
    # similarity fill for missing entries when forming their standard-residue costs.
    mean_self = sum(diag) / len(diag)
    minimum = min(sim.values())
    complete = {(a, b): sim.get((a, b), mean_self if a == b else minimum)
                for a in STANDARD_RESIDUES for b in STANDARD_RESIDUES}
    penalties = _empirical_costs(complete, STANDARD_RESIDUES, scale)
    return matrix.with_penalties(_full_vdjam_costs(penalties).tolist())


def load_cost_table(path: str | os.PathLike) -> "list[list[int]]":
    """Read an explicit integer substitution COST table into an ``amino_acids()``-ordered grid.

    Format: ``aa.1 aa.2 cost`` with a header, one row per unordered pair; costs are non-negative
    integers, zero on the diagonal, and the table is symmetrised on read. Unlike the VDJAM
    similarity table this is consumed directly, without the Gram transform -- that transform is
    lossy (seqtree keeps ``similarity`` and ``penalty`` separately for exactly this reason), so a
    matrix derived AS costs would not survive a round trip through similarities.

    Non-standard symbols (``B Z X *``) are NOT inferred from the table. A 190-entry table carries
    no information about them, and they are not inert: the V-loop templates are padded with
    characters outside the standard twenty, so whatever those rows contain silently rewrites the
    V-loop distances that feed the kernel. They are therefore carried over from BLOSUM62's own Gram
    penalties, rescaled to this table's range, so that every candidate matrix handles padding
    identically and a comparison between two tables isolates the 20x20 that is actually being
    varied. A cost table written out from BLOSUM62 reads back as BLOSUM62 exactly.
    """
    cost: dict[tuple[str, str], int] = {}
    with open(path) as fh:
        header = next(fh, "").split()
        if len(header) < 3:
            raise ValueError("cost table needs an 'aa.1 aa.2 cost' header")
        for line in fh:
            if not line.strip():
                continue
            a, b, value = line.split()
            number = float(value)
            if number < 0 or not number.is_integer():
                raise ValueError(f"substitution costs must be non-negative integers, got {value}")
            # The native count matrix multiplies by three before applying a factor of two.
            if number > (2**31 - 1) // 6:
                raise ValueError("substitution cost exceeds the native integer range")
            if (a, b) in cost and cost[a, b] != number:
                raise ValueError(f"conflicting substitution costs for {a} and {b}")
            cost[(a, b)] = cost[(b, a)] = int(number)
    if not cost:
        raise ValueError("cost table is empty")
    if any(cost.get((a, a), 0) for a, _ in cost):
        raise ValueError("a substitution cost table must be zero on the diagonal")

    return pad_cost_table(cost)


def pad_cost_table(cost: "dict[tuple[str, str], int]") -> "list[list[int]]":
    """Extend standard-residue costs to the full ``amino_acids()`` grid, padding included.

    ``cost`` carries the twenty standard residues. The non-standard symbols are taken from
    BLOSUM62's own Gram penalties rescaled to this table's range, for the reason given in
    :func:`load_cost_table`: the V-loop templates are padded with them, so a comparison
    between two candidate matrices must vary only the twenty that are being compared.
    """
    standard = STANDARD_RESIDUES
    missing = [(a, b) for i, a in enumerate(standard) for b in standard[i + 1:]
               if (a, b) not in cost]
    if missing:
        raise ValueError(f"cost table is missing {len(missing)} standard pairs, e.g. {missing[:3]}")

    from seqtree import SubstitutionMatrix
    reference = SubstitutionMatrix.blosum62()
    reference_top = max(reference.penalty(a, b) for a in standard for b in standard)
    scale = (max(cost.values()) / reference_top) if reference_top else 1.0

    order = amino_acids()
    grid = [[0 for _ in order] for _ in order]
    for i, a in enumerate(order):
        for k, b in enumerate(order):
            if a == b:
                continue
            if a in standard and b in standard:
                grid[i][k] = cost[(a, b)]
            else:
                grid[i][k] = int(round(reference.penalty(a, b) * scale))
    return grid


IMGT_CLASSES={a:group[0] for group in ('AILV','RHK','CM','ST','DE','NQ','G','F','P','W','Y') for a in group}


def _is_cost_table(matrix):
    """An explicit substitution-cost table, given as a filesystem path."""
    from pathlib import Path
    return isinstance(matrix, (str, Path)) and str(matrix) and Path(matrix).is_file()


#: ``rearrangement-<species>-<locus>`` reads the substitution log-odds off the bundled
#: recombination model of that locus. The table is derived from an immutable bundled model
#: on every call rather than shipped, so there is nothing on disk to go stale.
REARRANGEMENT_PREFIX = 'rearrangement-'
#: Every built-in table name. ``vdjam`` is the deployed one; the rest are ablation
#: comparators and the discrete endpoint of the graded axis. A caller resolving a
#: ``--matrix`` argument must test against this before treating the string as a file
#: path, or a file of the same name in the working directory silently wins.
NAMED_MATRICES = ('vdjam', 'blosum62', 'pam250', 'mj', 'unit')
#: Each entry is the ``(locus, organism)`` pair :func:`vdjtools.model.load_bundled` takes.
#: Not the bundled directory name: ``mouse_TRA`` is vdjtools' internal key, and passing it
#: as ``locus`` builds the key ``MOUSE_TRA``, which resolves only on a case-insensitive
#: filesystem and raises on Linux.
REARRANGEMENT_MODELS = {('human', 'TRA'): ('TRA', 'human'), ('human', 'TRB'): ('TRB', 'human'),
                        ('mouse', 'TRA'): ('TRA', 'mouse'), ('mouse', 'TRB'): ('TRB', 'mouse')}


def rearrangement_model(name):
    """Load the bundled vdjtools model shared by scoring and matrix export."""
    parts = name[len(REARRANGEMENT_PREFIX):].split('-')
    bundled = REARRANGEMENT_MODELS.get(tuple(parts)) if len(parts) == 2 else None
    if bundled is None:
        raise ValueError(f'unknown rearrangement model {name} must name one of '
                         + ', '.join(f'{REARRANGEMENT_PREFIX}{s}-{l}'
                                     for s, l in sorted(REARRANGEMENT_MODELS)))
    from vdjtools.model import load_bundled
    return load_bundled(bundled[0], organism=bundled[1])


def _rearrangement_costs(name):
    """Costs for a ``rearrangement-<species>-<locus>`` matrix name, or None."""
    import numpy as np

    if not isinstance(name, str) or not name.startswith(REARRANGEMENT_PREFIX):
        return None
    from seqtree import amino_acids
    from .rearrangement import RESOLVED_SCALE, STANDARD, cost_table
    # Scored at the resolved scale, not the half-bit printing unit, so this table is not
    # tying a fifth of its residue pairs; and padded with the ceiling, like the empirical
    # table, so a symbol no junction contains can never set the geometry's distance unit.
    table = cost_table(rearrangement_model(name), scale=RESOLVED_SCALE)
    symbols = amino_acids()
    costs = np.full((len(symbols), len(symbols)), int(table.max()), dtype=np.int32)
    index = [symbols.index(a) for a in STANDARD]
    costs[np.ix_(index, index)] = table.astype(np.int32)
    np.fill_diagonal(costs, 0)
    return costs


def _substitution_costs(alphabet='full', matrix='vdjam'):
    """Original costs or their ordered IMGT-class compatibility projection.

    Keep raw sequence encodings: zero class cost does not imply raw identity.
    Integer replay geometries use this table for junctions, V loops and gap units.
    """
    import numpy as np

    if alphabet not in ('full', 'imgt'):
        raise ValueError('alphabet must be full or imgt')
    named = NAMED_MATRICES
    derived = isinstance(matrix, str) and matrix.startswith(REARRANGEMENT_PREFIX)
    explicit = not derived and matrix not in named and _is_cost_table(matrix)
    if not explicit and not derived and matrix not in named:
        raise ValueError('matrix must be vdjam, blosum62, pam250, mj, unit, '
                         f'{REARRANGEMENT_PREFIX}<species>-<locus> or a cost-table path')
    symbols=amino_acids()
    if matrix == 'unit':
        # The discrete end of the family: every non-identity substitution costs the
        # same, so the junction term is the Hamming distance in units of that cost.
        # The cost is the deployed scale, not 1, so a radius expressed in distance
        # units means the same number of residues on either table.
        scale = int(np.max(_substitution_costs(alphabet)))
        return (scale * (1 - np.eye(len(symbols), dtype=np.int32))).astype(np.int32)
    if derived:
        return _rearrangement_costs(matrix)
    if explicit:
        # An explicit table is already a cost matrix; it is NOT put through the Gram transform,
        # which is lossy and would not reproduce the costs it was derived as.
        return np.asarray(load_cost_table(matrix), dtype=np.int32)
    if matrix == 'vdjam':
        # One derivation, from the one canonical table. seqtree's alphabet carries the
        # IUPAC ambiguity codes and the stop so an alignment can read any sequence; no
        # junction contains them, and they take the ceiling rather than a neutral fill,
        # which previously let an invented (C,B) entry set the whole geometry's unit.
        costs = _full_vdjam_costs(load_vdjam_penalties())
    else:
        b=getattr(SubstitutionMatrix, {'mj':'structural'}.get(matrix,matrix))()
        costs=np.asarray([[b.penalty(a,c) for c in symbols] for a in symbols],dtype=np.int32)
    if alphabet=='full':return costs
    groups={}
    for i,a in enumerate(symbols):groups.setdefault(IMGT_CLASSES.get(a,a),[]).append(i)
    result=costs.copy()
    for a,ai in groups.items():
        for b,bi in groups.items():
            block=np.ix_(ai,bi)
            result[block]=0 if a==b else costs[block].min()
    return result


def germline_costs(ceiling: float) -> np.ndarray:
    """Scale BLOSUM62 Gram penalties to the requested maximum among real residues.

    Templated V positions retain BLOSUM62's cysteine exchanges. The special
    cysteine ceiling and junction prior belong to the rearranged junction.
    """
    import numpy as np

    if not np.isfinite(ceiling) or ceiling <= 0:
        raise ValueError("the germline substitution ceiling must be finite and positive")
    costs = _substitution_costs(matrix="blosum62")
    canonical = [amino_acids().index(a) for a in STANDARD_RESIDUES]
    return costs * (ceiling / costs[np.ix_(canonical, canonical)].max())


def distance_units(costs=None):
    """Maximum cost and integer quantum of an integer substitution matrix.

    Integer VDJAM has a cysteine ceiling of 1,453. Annotation uses float64
    penalties and divides by the unrounded ceiling / 4 for reporting.
    """
    import numpy as np

    costs=_substitution_costs() if costs is None else costs
    if not np.isfinite(costs).all() or np.any(costs<0) or np.any(costs!=np.floor(costs)):
        raise ValueError('substitution matrix requires a finite positive distance scale')
    scale=np.max(costs)
    if scale<=0:
        raise ValueError('substitution matrix requires a finite positive distance scale')
    return int(scale),int(np.gcd.reduce(costs[costs>0].astype(np.int64)))


def graded_costs(discreteness, alphabet='full', matrix='vdjam'):
    """One axis from the deployed substitution geometry to plain mismatch counting.

    ``discreteness`` is a fraction. At 0 the table is the deployed geometry. At 1
    every non-identity substitution costs the same maximum, which makes the
    junction term the Hamming distance in units of that maximum, so an integer
    radius accepts exactly the same hits as Hamming matching at that radius --
    and a radius of zero accepts exactly the identical junctions. Between the two
    the table is the rounded convex combination, which stays integral so that
    :func:`distance_units` keeps reporting one scale for both ends.

    This is the parameter that makes exact matching, one-mismatch matching and the
    full score three settings of one rule rather than three different programs.
    """
    import math
    import numpy as np

    if isinstance(discreteness, bool) or not isinstance(discreteness, (int, float)):
        raise ValueError('discreteness must be a number')
    if not math.isfinite(discreteness) or not 0 <= discreteness <= 1:
        raise ValueError('discreteness must lie between 0 and 1')
    graded = _substitution_costs(alphabet, matrix)
    # The discrete endpoint charges every non-identity substitution the maximum of the table
    # being graded. The native table maximum sets this endpoint's scale.
    discrete = (int(np.max(graded))*(1-np.eye(len(graded),dtype=np.int32))).astype(np.int32)
    if discreteness == 0:
        return graded
    if discreteness == 1:
        return discrete
    return np.rint((1 - discreteness) * graded + discreteness * discrete).astype(np.int32)


def distance_cutoff(radius):
    """Floor a decimal distance to native units, without repeated float rounding."""
    from decimal import Decimal, ROUND_FLOOR
    import numpy as np

    if not np.isfinite(radius) or radius<0:
        raise ValueError('radius must be finite and nonnegative')
    return int((Decimal(str(radius))*200).to_integral_value(rounding=ROUND_FLOOR))
