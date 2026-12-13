"""Count the union of receptor neighborhoods in each sample."""
import polars as pl

from ..io.airr import _read_pair, _unique_id, read_table
from ..io.columns import _integer_count


def _table(source, required):
    frame = source if isinstance(source, pl.DataFrame) else read_table(source)
    if missing := set(required) - set(frame.columns):
        raise ValueError(f"missing columns: {sorted(missing)}")
    return frame


def _population(source, axis, identity, group, label, count=None):
    frame = _table(source, [c for c in (identity, group, count) if c is not None])
    if not frame.height:
        raise ValueError(f"empty {axis} population")
    if identity is not None:
        _unique_id(frame, identity)
    key = pl.col(identity) if identity is not None else pl.int_range(pl.len())
    result = frame.select(
        key.cast(pl.String).alias(axis),
        (pl.col(group).cast(pl.String) if group is not None else pl.lit("all")).alias(label),
        *([_integer_count(count).alias("_count")] if count is not None else []),
    )
    if result[label].fill_null("").str.strip_chars().eq("").any():
        raise ValueError(f"{label} cannot be missing or blank")
    if count is not None and result["_count"].null_count():
        raise ValueError(f"{count} must contain non-negative integer counts")
    return result


def summarize_neighborhoods(edges, queries, reference, *, id_col=None, reference_id_col=None,
                            group_col=None, sample_col="sample_id", count_col=None):
    """Count distinct matched reference rows per query group and sample.

    Supply the long output of receptor_distances and both original populations
    as Polars frames or table paths. Use the same ID columns as the search
    (zero-based row positions by default). Reference IDs must be unique across
    samples. All queries form one group unless group_col names a query column.
    Pass sample_col=None for a single sample. Each reference row contributes
    once within a group, even when multiple queries select it. Without count_col
    each row has weight one. Zero total weight gives a null fraction.
    """
    queries, reference = _read_pair(queries, reference)
    q = _population(queries, "query", id_col, group_col, "query_group")
    r = _population(reference, "reference", reference_id_col, sample_col, "sample_id", count_col)
    if count_col is None:
        r = r.with_columns(_count=pl.lit(1, dtype=pl.Int64))
    raw = _table(edges, ["query", "reference", "distance"])
    e = raw.select(pl.col("query", "reference").cast(pl.String), pl.col("distance").cast(pl.Float64, strict=False))
    if (e["distance"].null_count() != raw["distance"].null_count() or
            e.filter(pl.col("query").is_null() |
                     (pl.col("reference").is_null() != pl.col("distance").is_null()) |
                     ~pl.col("distance").is_finite() | (pl.col("distance") < 0)).height):
        raise ValueError("edges require a query and a finite nonnegative distance for each reference")
    hits = e.join(q, on="query", how="left", validate="m:1")
    if hits["query_group"].null_count():
        raise ValueError("edge query absent from query population")
    hits = hits.drop_nulls("reference").join(r, on="reference", how="left", validate="m:1")
    if hits["sample_id"].null_count():
        raise ValueError("edge reference absent from reference population")

    keys = ["query_group", "sample_id"]
    totals = q.group_by("query_group").len("n_queries").join(
        r.group_by("sample_id").agg(n_receptors=pl.len(),
                                    total_count=pl.col("_count").cast(pl.Int128).sum()), how="cross")
    evidence = hits.group_by(keys).agg(
        n_supported_queries=pl.col("query").n_unique(), nearest_distance=pl.col("distance").min())
    matched = hits.unique(["query_group", "reference"]).group_by(keys).agg(
        n_matched=pl.len(), matched_count=pl.col("_count").cast(pl.Int128).sum())
    return (totals.join(evidence, on=keys, how="left").join(matched, on=keys, how="left")
            .with_columns(pl.col("n_supported_queries", "n_matched", "matched_count").fill_null(0))
            .with_columns(matched_fraction=pl.when(pl.col("total_count") > 0)
                          .then(pl.col("matched_count") / pl.col("total_count")))
            .select(*keys, pl.exclude(keys)).sort(keys))
