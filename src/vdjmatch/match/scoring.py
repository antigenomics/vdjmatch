"""TCR substitution scoring: load the bundled VDJAM matrix into a seqtree SubstitutionMatrix.

``vdjam.txt`` is a 20x20 amino-acid *similarity* table (log-odds; higher = more interchangeable
without changing specificity). Native similarity scores retain the scaled source entries.
Search and geometry share the integer cost grid, including the cysteine and padding ceiling.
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
    to the units used by the alignment. The published integer scorer separately
    rounds each similarity before applying the same formula.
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
