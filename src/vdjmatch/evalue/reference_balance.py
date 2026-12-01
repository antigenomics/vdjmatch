"""Fixed-reference source weights and score offsets for neighborhood replay."""

import numpy as np


def source_mass(keys, ids, pool):
    """Allocate equal total mass per source and keep the pool mean weight at one."""
    if not len(keys):
        return None
    key, source = np.unique(np.column_stack((keys, ids)), axis=0).T
    _, source_index, size = np.unique(source, return_inverse=True, return_counts=True)
    if len(size) == 1:
        return None
    local = np.searchsorted(pool, key)
    mass = np.bincount(local, weights=1 / size[source_index], minlength=len(pool))
    known = mass > 0
    mass[known] /= mass[known].mean()
    mass[~known] = 1
    return None if np.all(mass == 1) else mass


def reference_pool_weights(rows, targets, groups, controls):
    """Prepare weights for fixed target and compatible competitor pools."""
    import polars as pl
    from ..aggregate.candidates import PMHC
    from ..db.schema import mhc_compatible

    source = pl.col("reference_id").str.strip_chars()
    rows = (rows.select("reference_key", *PMHC, source).drop_nulls()
            .filter(pl.col("reference_id") != "").unique())
    ids = rows.select("reference_id").unique().sort("reference_id").with_row_index("source")
    rows = rows.join(ids, on="reference_id", validate="m:1")
    by_class = rows.partition_by("mhc_class", as_dict=True)
    compatible = {}
    for a, b, cls in targets.select("mhc_a", "mhc_b", "mhc_class").unique().iter_rows():
        matching = by_class.get((cls,), rows.head(0)).filter(
            mhc_compatible("mhc_a", a) & mhc_compatible("mhc_b", b))
        compatible[a, b, cls] = [matching[c].to_numpy() for c in ("reference_key", "source", "epitope")]

    for (peptide, a, b, cls), own, other in zip(targets.select(PMHC).iter_rows(), groups, controls, strict=True):
        keys, ids, peptides = compatible[a, b, cls]
        target = (peptides == peptide) & np.isin(keys, own)
        control = (peptides != peptide) & np.isin(keys, other)
        yield dict(target_weights=source_mass(keys[target], ids[target], own),
                   control_weights=source_mass(keys[control], ids[control], other))


def median_offset(scores, contribution=None):
    """A quarter of the finite-score median, or its tie-inclusive component."""
    finite = np.isfinite(scores)
    counts = finite.sum(axis=1, keepdims=True)
    lower = np.maximum(0, (counts - 1) // 2)
    upper = counts // 2
    ordered = np.sort(np.where(finite, scores, np.inf), axis=1)
    center = np.take_along_axis(ordered, np.column_stack((lower, upper)), axis=1)
    if contribution is None:
        return np.where(counts > 0, center.mean(axis=1, keepdims=True), 0) / 4
    ties = finite[:, :, None] & (scores[:, :, None] == center[:, None, :])
    weights = ties / np.maximum(1, ties.sum(axis=1, keepdims=True))
    return (contribution * weights.mean(axis=2)).sum(axis=1, keepdims=True) / 4
