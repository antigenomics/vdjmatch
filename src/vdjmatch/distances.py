"""Receptor distances in the deployed scoring units."""

from __future__ import annotations

from numbers import Integral, Real
from os import PathLike

import numpy as np
import polars as pl
from vdjtools.cores import kernel_threads

from .config import DEFAULT_RULE, V_REGION_COPIES
from .io.airr import _unique_id, read_table
from .io.columns import junction_column
from .match.score_rule import POSITION_WEIGHTINGS, deployed_scale
from .match.v_loop_model import resolve_with_fallback
from .runner.scoring import CHAINS, _distance_blocks, resolve_scoring_rule



def receptor_distances(
    queries: pl.DataFrame | str | PathLike, reference: pl.DataFrame | str | PathLike | None = None, *,
    locus: str = "TRB", species: str = "human",
    id_col: str | None = None, reference_id_col: str | None = None,
    radius: float | None = None, nearest: int | None = None,
    keep_unmatched: bool = False, exclude_self: bool = False, threads: int = 0,
    junction_col: str = "junction_aa", v_col: str = "v_call",
    alpha_junction_col: str = "junction_aa_alpha", alpha_v_col: str = "v_call_alpha",
    score_matrix: str | None = None, score_regions: str = DEFAULT_RULE["regions"],
    score_position_weighting: str = DEFAULT_RULE["weighting"],
    score_mhc_class: str | None = None, score_interface_weight: float = 0.0,
) -> pl.DataFrame:
    """Return query, reference and distance columns in input row order.

    Supply Polars frames or repertoire paths. With one table, both axes use the
    same rows and IDs, and exclude_self removes only the diagonal. IDs default
    to zero-based row indices. Radius is inclusive. Nearest retains every tie
    at the requested rank. Keep unmatched queries with a null reference and
    distance by setting keep_unmatched=True. Use the dist CLI for large outputs.
    """
    # The CLI historically permits a negative radius to request a header-only file.
    if isinstance(radius, Real) and radius < 0:
        raise ValueError("radius must be nonnegative")
    return pl.concat(_pair_blocks(
        queries, reference, locus=locus, species=species, id_col=id_col,
        reference_id_col=reference_id_col, radius=radius, nearest=nearest,
        keep_unmatched=keep_unmatched, exclude_self=exclude_self, threads=threads,
        junction_col=junction_col, v_col=v_col, alpha_junction_col=alpha_junction_col,
        alpha_v_col=alpha_v_col, score_matrix=score_matrix, score_regions=score_regions,
        score_position_weighting=score_position_weighting, score_mhc_class=score_mhc_class,
        score_interface_weight=score_interface_weight))


def _ids(frame, column):
    if column is None:
        return pl.int_range(frame.height, eager=True)
    if column not in frame.columns:
        raise ValueError(f"{column} absent from the input")
    _unique_id(frame, column)
    return frame[column]


def _receptors(frame, chains, model, species, junction_col, v_col, alpha_junction_col, alpha_v_col):
    """Normalize each chain for the same distance blocks that score targets."""
    from .evalue.v_alleles import _eligible

    columns = [(junction_col, v_col)]
    aliases = {"v_call": ("v",)}
    if chains == "ab":
        columns.insert(0, (alpha_junction_col, alpha_v_col))
        aliases = {"v_call_alpha": ("v_alpha",), "v_call": ("v_call_beta", "v_beta"),
                   "junction_aa": ("junction_aa_beta", "cdr3_aa_beta", "cdr3_beta")}

    def column(name):
        return next((key for key in (name, *aliases.get(name, ())) if key in frame.columns), name)

    data = {}
    for chain, (junction, v) in zip(chains, columns, strict=True):
        junction, v = junction_column(frame, column(junction)), column(v)
        if junction not in frame.columns:
            raise ValueError(f"{junction} absent from the input")
        if v not in frame.columns and v not in {"v_call", "v_call_alpha"}:
            raise ValueError(f"{v} absent from the input")
        seq = frame[junction].cast(pl.String).str.strip_chars().str.to_uppercase()
        calls = frame[v] if v in frame.columns else pl.repeat(None, frame.height, dtype=pl.String, eager=True)
        alleles, _, _ = resolve_with_fallback(calls, model, locus="TRA" if chain == "a" else "TRB",
                                              junctions=seq, species=species)
        data["cdr3" + chain] = seq
        data["native" + chain] = alleles
    normalized = pl.DataFrame(data)
    if not normalized.select(_eligible(chains, "native", 5).all()).item():
        raise ValueError("dist requires canonical junctions of length >=5 and resolvable V alleles")
    return normalized


def _pairs(plane, indices, query_ids, reference_ids, *, radius, nearest, keep_unmatched, exclude_self):
    if exclude_self:
        plane[np.arange(len(indices)), indices] = np.inf
    keep = np.isfinite(plane)
    if radius is not None:
        keep &= plane <= radius
    if nearest is not None and nearest < plane.shape[1]:
        plane[~keep] = np.inf
        cutoff = (plane.min(axis=1) if nearest == 1 else
                  np.partition(plane, nearest - 1, axis=1)[:, nearest - 1])
        keep &= plane <= cutoff[:, None]
    if keep_unmatched:
        missing = ~keep.any(axis=1)
        keep[missing, 0] = True  # placeholder preserves the query's position
    rows, cols = np.nonzero(keep)
    pairs = pl.DataFrame({"query": query_ids.gather(indices[rows]),
                          "reference": reference_ids.gather(cols),
                          "distance": plane[rows, cols]})
    if keep_unmatched and missing.any():
        pairs = pairs.with_columns(pl.when(~pl.Series(missing[rows])).then(pl.col("reference", "distance")))
    return pairs


def _pair_blocks(queries, reference, *, locus, species, id_col, reference_id_col, radius,
                 nearest, keep_unmatched, exclude_self, threads, score_matrix, score_regions,
                 score_position_weighting, score_mhc_class, score_interface_weight, **columns):
    threads = kernel_threads(threads)
    if locus not in CHAINS or species not in ("human", "mouse"):
        raise ValueError("expected locus TRA, TRB or paired and species human or mouse")
    if nearest is not None and (isinstance(nearest, bool) or not isinstance(nearest, Integral) or nearest < 1):
        raise ValueError("nearest must be a positive integer")
    if radius is not None and (isinstance(radius, bool) or not isinstance(radius, Real)
                               or not np.isfinite(radius)):
        raise ValueError("radius must be finite")
    if not isinstance(exclude_self, bool) or not isinstance(keep_unmatched, bool):
        raise ValueError("exclude_self and keep_unmatched must be booleans")
    if exclude_self and reference is not None:
        raise ValueError("exclude_self requires omitting the reference table")
    if score_matrix not in (None, "vdjam", "rearrangement") or score_regions not in V_REGION_COPIES:
        raise ValueError("unsupported score_matrix or score_regions")
    if score_position_weighting not in POSITION_WEIGHTINGS or score_mhc_class not in (None, "MHCI", "MHCII"):
        raise ValueError("unsupported score_position_weighting or score_mhc_class")
    if not np.isfinite(score_interface_weight) or score_interface_weight < 0:
        raise ValueError("score_interface_weight must be finite and nonnegative")

    def table(source):
        return source if isinstance(source, pl.DataFrame) else read_table(source)

    q = table(queries)
    r = q if reference is None else table(reference)
    query_ids = _ids(q, id_col)
    ref_ids = query_ids if reference is None and reference_id_col is None else _ids(r, reference_id_col)
    if q.is_empty() or r.is_empty():
        yield pl.DataFrame({"query": query_ids if keep_unmatched else query_ids.head(0)}).with_columns(
            pl.lit(None, dtype=ref_ids.dtype).alias("reference"), pl.lit(None, dtype=pl.Float64).alias("distance"))
        return

    chains = CHAINS[locus]
    context, options, matrix, _ = resolve_scoring_rule(
        species=species, locus=locus, chains=chains, matrix=score_matrix, regions=score_regions,
        mhc_class=score_mhc_class, weighting=score_position_weighting, interface_weight=score_interface_weight)
    query = _receptors(q, chains, context["model"], species, **columns)
    fixed = query if reference is None else _receptors(r, chains, context["model"], species, **columns)
    # VDJAM uses the target scorer's exact divisor. Preserve the existing
    # multiplication order for the integer rearrangement table.
    if matrix != "vdjam":
        options.pop("cost_table_scale")
    for indices, plane, _ in _distance_blocks(query, fixed, context, threads=threads, exclude_exact=False,
                                             columns=fixed.height, locus=locus, native_only=True, **options):
        if matrix != "vdjam":
            plane *= deployed_scale(context)
        yield _pairs(plane, indices, query_ids, ref_ids, radius=radius, nearest=nearest,
                     keep_unmatched=keep_unmatched, exclude_self=exclude_self)
