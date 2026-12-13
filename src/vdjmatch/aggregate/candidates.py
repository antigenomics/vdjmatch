"""Per-pMHC evidence; NED ranks candidates, enrichment tests the stated reference set.

NED-v1 is the size-invariant +1-control neighbour-density formula in the existing
holdout scorer. It is a ranking statistic, not a posterior probability of specificity.
"""

from __future__ import annotations

import math

import polars as pl
from seqtree.evalue import evalue_result

from ..match.engine import _genefam

PMHC = ["epitope", "mhc_a", "mhc_b", "mhc_class"]
CLONE = ["db_cdr3", "db_v", "db_j"]
ESTIMATOR = "ned-v1"


def candidate_schema(query_id_type=pl.UInt32):
    return {
        "query_id": query_id_type,
        **{
            c: pl.String
            for c in PMHC
            + [
                "query_cdr3",
                "query_v",
                "query_j",
                "query_locus",
                "estimator",
                "calibration",
            ]
        },
        **{
            c: pl.UInt32
            for c in [
                "rank",
                "n_target",
                "n_records",
                "n_clonotypes",
                "n_studies",
                "n_competing_clonotypes",
                "n_reference",
                "n_control",
                "nearest_edits",
                "n_exact",
                "n_hits",
            ]
        },
        "distance_sum": pl.UInt64,
        "nearest_score": pl.Int32,
        "db_score": pl.Int64,
        **{
            c: pl.Float64
            for c in [
                "ned_score",
                "competing_score",
                "score_margin",
                "E",
                "p_enrichment",
                "p_any",
            ]
        },
        "rule_of_three": pl.Boolean,
    }


def candidates(
    hits,
    reference,
    controls=None,
    *,
    control_size=None,
    score_scale=400.0,
    soft_v=True,
    species="human",
    match_v=False,
    match_j=False,
    control_counts=None,
    distance_column="edits",
    background_mass=False,
    control_totals=None,
    exclude_exact=False,
    control_sizes=None,
):
    """Reduce independent observations to candidate evidence for each stable query_id.

    ``controls``: hit table query_id/edits, one row per unique control sequence match.
    Counts use unique (junction,V,J) keys; study support excludes empty identifiers.
    ``control_size=None`` requests explicitly uncalibrated ranking. The retained
    fixed-scope matcher uses historical soft V similarity (weight 0.25 across families);
    unknown and missing calls are neutral.
    Exact-hit filtering does not decrement reference or control model populations.
    The legacy ``fixed_ball_punctured`` label denotes hit exclusion only.
    """
    if background_mass and (control_size is None or soft_v):
        raise ValueError("background-mass scoring requires controls and soft_v=False")
    if distance_column not in {"edits", "score"}:
        raise ValueError("distance_column must be edits or score")
    if controls is not None and control_counts is not None:
        raise ValueError("supply control hits or cumulative control counts, not both")
    if not math.isfinite(score_scale) or score_scale <= 0:
        raise ValueError("score_scale must be positive")
    if control_size is not None and control_size <= 0:
        raise ValueError("control index is empty")
    dtype = hits.schema.get("query_id", pl.UInt32)
    if hits.height == 0:
        return pl.DataFrame(schema=candidate_schema(dtype))
    h = hits.with_columns(
        (pl.col("n_subs").cast(pl.UInt32) + pl.col("n_ins") + pl.col("n_dels")).alias(
            "edits"
        ),
        pl.col("query_v").alias("_qv"),
        pl.col("db_v").alias("_dv"),
        pl.col("reference_id").cast(pl.String),
        pl.col("vdjdb_score").cast(pl.Int64, strict=False).fill_null(0),
    )
    groups = ["query_id", *PMHC]
    obs = h.group_by(groups).agg(
        pl.len().alias("n_records"),
        pl.col("reference_id")
        .filter(pl.col("reference_id").is_not_null() & (pl.col("reference_id") != ""))
        .n_unique()
        .alias("n_studies"),
        pl.col("vdjdb_score").max().alias("db_score"),
    )
    # Search-key evidence is independent of observation multiplicity.
    u = h.sort("score").unique(subset=[*groups, *CLONE], maintain_order=True)
    if control_counts is not None:
        u = u.join(
            control_counts.select("query_id", distance_column, "_nc"),
            on=["query_id", distance_column], how="left", validate="m:1",
        )
        if u["_nc"].null_count() or u.filter(pl.col("_nc") < 0).height:
            raise ValueError("cumulative control counts must cover every target score and be nonnegative")
    elif controls is not None and controls.height:
        hist = (
            controls.group_by("query_id", distance_column)
            .len()
            .sort(["query_id", distance_column])
            .with_columns(pl.col("len").cum_sum().over("query_id").alias("_nc"))
            .drop("len")
        )
        u = u.sort(["query_id", distance_column]).join_asof(
            hist, on=distance_column, by="query_id", strategy="backward", check_sortedness=False
        )
    else:
        u = u.with_columns(pl.lit(0, dtype=pl.UInt32).alias("_nc"))
    u = u.with_columns(pl.col("_nc").fill_null(0))
    if soft_v and "_vweight" not in u.columns:
        from ..match.vgene import soft_v_weights

        pairs = u.select("_qv", "_dv").drop_nulls().unique()
        weights = soft_v_weights(pairs, species)
        pairs = pairs.with_columns(pl.Series("_vweight", weights, dtype=pl.Float64))
        u = u.join(pairs, on=["_qv", "_dv"], how="left", validate="m:1").with_columns(
            pl.col("_vweight").fill_null(1.0)
        )
    if background_mass:
        # Split one vote per junction across its V/J keys.
        weight = 1.0 / ((pl.col("_nc") + 1) * pl.len().over([*groups, "db_cdr3"]))
    else:
        vweight = pl.col("_vweight") if soft_v else 1.0
        weight = vweight * (-pl.col("score") / score_scale).exp() / (pl.col("_nc") + 1)
    u = u.with_columns(_w=weight)
    out = u.group_by(groups).agg(
        pl.len().alias("n_clonotypes"),
        pl.col("db_cdr3").n_unique().alias("n_target"),
        pl.col("edits").min().alias("nearest_edits"),
        pl.col("edits").cast(pl.UInt64).sum().alias("distance_sum"),
        pl.col("score").min().alias("nearest_score"),
        (pl.col("query_cdr3") == pl.col("db_cdr3")).sum().cast(pl.UInt32).alias("n_exact"),
        pl.col("_w").sum().alias("ned_score"),
        *[
            pl.col(c).first()
            for c in ["query_cdr3", "query_v", "query_j", "query_locus"]
        ],
    )
    if distance_column == "score":
        out = out.with_columns(
            pl.lit(None, dtype=pl.UInt32).alias("nearest_edits"),
            pl.lit(None, dtype=pl.UInt64).alias("distance_sum"),
        )
    out = out.join(obs, on=groups, nulls_equal=True, validate="1:1").join(
        competing_clones(u, groups, CLONE), on=groups, nulls_equal=True)
    # Reference sizes obey the same V/J restrictions as target hits.
    r = reference.rename({"cdr3": "db_cdr3", "v": "db_v", "j": "db_j"})
    covkeys = PMHC.copy()
    joinkeys = PMHC.copy()
    if match_v:
        r = r.with_columns(_genefam(pl.col("db_v")).alias("_qv"))
        out = out.with_columns(_genefam(pl.col("query_v")).alias("_qv"))
        covkeys.append("_qv")
        joinkeys.append("_qv")
    if match_j:
        r = r.with_columns(_genefam(pl.col("db_j")).alias("_qj"))
        out = out.with_columns(_genefam(pl.col("query_j")).alias("_qj"))
        covkeys.append("_qj")
        joinkeys.append("_qj")
    coverage = (
        r.unique(subset=[*covkeys, "db_cdr3"])
        .group_by(covkeys)
        .len()
        .rename({"len": "n_reference"})
    )
    out = out.join(coverage, on=joinkeys, how="left", nulls_equal=True, validate="m:1")
    if control_size is not None:
        if control_sizes is not None:
            out = out.join(control_sizes, on="query_id", how="left", validate="m:1")
            if out["_control_size"].null_count():
                raise ValueError("control sizes must cover every candidate query")
        else:
            out = out.with_columns(pl.lit(control_size).alias("_control_size"))
        if (out["_control_size"] < 0).any():
            raise ValueError("control population sizes must be nonnegative")
    if background_mass:
        out = out.with_columns((pl.col("ned_score") * pl.col("_control_size") / pl.col("n_reference")).alias("ned_score"))
    if control_totals is not None:
        out = out.join(control_totals, on="query_id", how="left", validate="m:1")
        if out["n_control"].null_count():
            raise ValueError("control totals must cover every candidate query")
    elif controls is not None:
        counts = controls.group_by("query_id").len().rename({"len": "n_control"})
        out = out.join(counts, on="query_id", how="left").with_columns(
            pl.col("n_control").fill_null(0)
        )
    else:
        out = out.with_columns(pl.lit(0, dtype=pl.UInt32).alias("n_control"))
    # Public upstream statistics; no target re-search. One reduction per candidate.
    if control_size is not None:
        stats = [
            evalue_result(nt, nc, nr, size) if size > 0 else
            {"E": None, "p_enrichment": None, "p_any": None, "rule_of_three": False}
            for nt, nc, nr, size in out.select(
                "n_target", "n_control", "n_reference", "_control_size"
            ).iter_rows()
        ]
        out = out.with_columns(
            *[
                pl.Series(c, [s[c] for s in stats])
                for c in ["E", "p_enrichment", "p_any", "rule_of_three"]
            ],
            pl.when(pl.col("_control_size") == 0).then(pl.lit("unavailable_empty_control"))
            .otherwise(pl.lit("fixed_ball_punctured" if exclude_exact else "fixed_ball"))
            .alias("calibration"),
        ).drop("_control_size")
    else:
        out = out.with_columns(
            *[
                pl.lit(None, dtype=pl.Float64).alias(c)
                for c in ["E", "p_enrichment", "p_any"]
            ],
            pl.lit(False).alias("rule_of_three"),
            pl.lit("uncalibrated").alias("calibration"),
        )
    out = rank_candidates(out, ["query_id"], ["nearest_score", *PMHC]).with_columns(
        pl.col("n_records").sum().over("query_id").cast(pl.UInt32).alias("n_hits"),
        pl.lit("background-mass-v1" if background_mass else ESTIMATOR).alias("estimator"),
    )
    return out.select([pl.col(c).cast(t) for c, t in candidate_schema(dtype).items()])


def competing_clones(votes, groups, clone):
    """Count all clones except those supporting only this target. Each clone votes once per target."""
    return votes.select(
        *groups,
        total=pl.struct(clone).n_unique().over("query_id"),
        exclusive=pl.len().over(["query_id", *clone]) == 1,
    ).group_by(groups).agg(
        n_competing_clonotypes=pl.col("total").first() - pl.col("exclusive").sum()
    )


def rank_candidates(frame, groups, secondary=PMHC):
    """Rank by NED within each query or radius and subtract the best other score."""
    order = [*groups, "ned_score", *secondary]
    ranked = frame.sort(order, descending=[c == "ned_score" for c in order], nulls_last=True)
    score = pl.col("ned_score")
    rank = pl.int_range(1, pl.len() + 1).over(groups)
    other = pl.when(rank == 1).then(score.shift(-1).over(groups).fill_null(0.0)).otherwise(score.first().over(groups))
    return ranked.with_columns(rank=rank, competing_score=other).with_columns(
        score_margin=score - pl.col("competing_score"))
