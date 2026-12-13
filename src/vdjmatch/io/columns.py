"""Source-aware normalization of query junctions and their original identities."""

from __future__ import annotations

import polars as pl

AA = set("ACDEFGHIKLMNPQRSTVWY")
ALIASES: dict[str, tuple[str, ...]] = {
    "cdr3": ("junction_aa", "cdr3_aa", "cdr3"),
    "v": ("v_call", "v_gene", "v.segm", "v"),
    "j": ("j_call", "j_gene", "j.segm", "j"),
    "locus": ("locus", "chain", "gene"),
    "count": (
        "duplicate_count",
        "reads",
        "count",
        "clonecount",
        "clone count",
        "readcount",
        "read.count",
        "uniquetagcountmolecule",
    ),
    "pair_id": ("pair_id", "cell_id", "clone_id", "cloneid", "complex.id", "clonotype_id"),
}
_COUNT_FALLBACKS = ("count", "clone count", "clonecount", "readcount", "uniquetagcountmolecule",
                    "read.count", "number of reads", "count (templates/reads)", "templates")


def _count_column(df: pl.DataFrame) -> str | None:
    """Resolve supplied counts with the same precedence as count validation."""
    lower = {c.lower(): c for c in df.columns}
    name = next((lower[c] for c in ALIASES["count"] if c in lower), None)
    if name is not None:
        return name
    lower = {c.lower().lstrip("#"): c for c in df.columns}
    return next((lower[c] for c in _COUNT_FALLBACKS if c in lower), None)


def _resolve(df: pl.DataFrame) -> dict[str, str]:
    lower = {c.lower(): c for c in df.columns}
    found = {
        canon: next(lower[s] for s in srcs if s in lower)
        for canon, srcs in ALIASES.items()
        if any(s in lower for s in srcs)
    }
    if "count" not in found and (name := _count_column(df)) is not None:
        found["count"] = name
    return found


def _integer_count(name: str) -> pl.Expr:
    value = pl.col(name).cast(pl.String).str.strip_chars()
    return (
        pl.when(value.str.contains(r"^[+]?[0-9]+(?:\.0+)?$"))
        .then(value.str.replace(r"\.0+$", "").cast(pl.Int64, strict=False))
        .otherwise(pl.lit(None, dtype=pl.Int64))
    )


def validate_counts(df: pl.DataFrame) -> None:
    """Reject missing, malformed, fractional, negative or overflowing supplied counts."""
    name = _count_column(df)
    if name is None:
        return
    if df.select(_integer_count(name).is_null().any()).item():
        raise ValueError(
            f"{name} must contain non-negative integer counts without missing values"
        )


def require_anchors(frame, column, *, nucleotide=False):
    """Check ambiguous producer fields without repairing or removing anchors."""
    value = pl.col(column).cast(pl.String).str.strip_chars().str.to_uppercase()
    anchored = value.str.contains("^TG[TC]") if nucleotide else value.str.starts_with("C")
    valid = value.str.contains("^[ACGTN]+$" if nucleotide else "^[ACDEFGHIKLMNPQRSTVWY]+$")
    if frame.select((valid & ~anchored).any()).item():
        raise ValueError("AIRR input requires junction_aa with anchors. A bare cdr3_aa or cdr3 "
                         "cannot be matched without a supplied junction_aa "
                         "(initial C, or TGT/TGC for nucleotide junctions)")


def junction_column(frame, name="junction_aa"):
    """Resolve canonical and legacy junction names in CLI tables, including wide lanes.

    Explicit unknown fields stay unknown so the caller can name them in its error.
    For competing aliases of one chain prefer the declared full junction.
    """
    names = {column.lower(): column for column in frame.columns}
    key = name.lower()
    lane = next((suffix for suffix in ("_alpha", "_beta") if key.endswith(suffix)), "")
    field = key.removesuffix(lane) if lane else key
    if field not in ALIASES["cdr3"] or (field != "junction_aa" and key not in names):
        return name
    full = "junction_aa" + lane
    if full in names:
        return names[full]
    alias = names.get(key) or next((names[a + lane] for a in ALIASES["cdr3"] if a + lane in names), None)
    if alias is not None:
        require_anchors(frame, alias)
        return alias
    return name


def normalize_query(
    df: pl.DataFrame,
    valid_aa: bool = True,
    *,
    source: str = "auto",
    sequence_convention: str | None = None,
    return_report: bool = False,
):
    """Normalize junctions, preserving supplied query/sequence identities and row order.

    Prefer ``junction_aa`` over C-starting producer aliases. ``source='custom'`` requires an
    explicit ``sequence_convention='junction'`` for ambiguous sequence columns.
    Auto accepts legacy short-form producers and detects AIRR-specific fields. Bare IMGT CDR3s cannot be converted without anchors.
    ``return_report`` returns ``(frame, counts)`` with retained/dropped row counts.
    """
    if source not in {"auto", "airr", "legacy", "custom"}:
        raise ValueError(f"unknown query source {source!r}")
    if sequence_convention not in {None, "junction", "cdr3"}:
        raise ValueError("sequence_convention must be 'junction' or 'cdr3'")
    found = _resolve(df)
    if "cdr3" not in found:
        raise ValueError(f"no junction amino-acid column found; have {df.columns}")
    if found["cdr3"].lower() != "junction_aa":
        if sequence_convention == "cdr3":
            raise ValueError(
                "bare CDR3 input cannot be matched without a supplied junction_aa"
            )
        if source == "custom" and sequence_convention != "junction":
            raise ValueError("custom input requires sequence_convention='junction'")
        require_anchors(df, found["cdr3"])
    validate_counts(df)
    n_input = df.height
    # Select aliases instead of renaming: both junction_aa and legacy cdr3 may coexist.
    identity = [c for c in ("query_id", "sequence_id", "clone_id", "cloneid", "clonotype_id",
                            "source_query_id", "source_sequence_id", "original_v", "v_imputed", "original_j", "j_imputed") if c in df.columns]
    df = df.select(
        [pl.col(src).alias(canon) for canon, src in found.items()] + identity
    )
    df = df.with_columns(
        pl.col("cdr3").cast(pl.String).str.strip_chars().str.to_uppercase()
    )
    for col in ("v", "j"):
        if col not in df.columns:
            df = df.with_columns(pl.lit(None, dtype=pl.String).alias(col))
        else:
            df = df.with_columns(pl.col(col).cast(pl.String))
    if "locus" not in df.columns:
        prefix = pl.col('v').str.to_uppercase().str.slice(0, 3)
        df = df.with_columns(pl.when(prefix.is_in(['TRA','TRB','TRG','TRD','IGH','IGK','IGL'])).then(prefix).otherwise(None).alias('locus'))
    else:
        df = df.with_columns(pl.col("locus").cast(pl.String).str.to_uppercase())
    if "count" not in df.columns:
        df = df.with_columns(pl.lit(1, dtype=pl.Int64).alias("count"))
    else:
        df = df.with_columns(_integer_count("count").alias("count"))
    if "pair_id" not in df.columns:
        df = df.with_columns(pl.lit(None, dtype=pl.String).alias("pair_id"))
    else:
        df = df.with_columns(pl.col("pair_id").cast(pl.String))
    missing = pl.col("cdr3").is_null() | (pl.col("cdr3").str.len_chars() == 0)
    n_missing = df.select(missing.sum()).item()
    df = df.filter(~missing)
    n_nonmissing = df.height
    if valid_aa:
        df = df.filter(pl.col("cdr3").str.contains(r"^[ACDEFGHIKLMNPQRSTVWY]+$"))
    report = {
        "input_rows": n_input,
        "missing_sequences": n_missing,
        "invalid_sequences": n_nonmissing - df.height,
        "retained_rows": df.height,
        "dropped_rows": n_input - df.height,
    }
    df = df.select("cdr3", "v", "j", "locus", "count", "pair_id", *identity)
    return (df, report) if return_report else df


def repair_unknown_v(frame: pl.DataFrame, *, locus: str, species: str) -> pl.DataFrame:
    """Use ARDA's junction proposal only for V genes absent from its reference.

    Known calls, including nonfunctional/zero-model-mass genes, and junctions
    remain unchanged. Submitted calls and the repair flag accompany each row.
    """
    from arda.cdr3fix import load_anchors, markup_records, resolve_allele
    anchors=load_anchors(species)
    unresolved=[v for v in frame['v'].drop_nulls().unique()
                if not resolve_allele(v,'V',anchors,species)]
    keys=['junction_aa','v','j']
    frame=frame.with_columns(pl.col('v').alias('original_v'))
    unknown=frame.filter(pl.col('v').is_in(unresolved)).select(keys).unique(maintain_order=True)
    if unknown.height:
        records=markup_records(unknown.with_columns(pl.lit('').alias('v')),
                               cdr3='junction_aa',organism=species,max_replace=0)
        lookup=unknown.with_columns(pl.Series('_proposed_v',[
            r.v_call.split(',')[0].split('*')[0] if r.locus==locus and r.v_call else None
            for r in records],dtype=pl.String))
        frame=frame.join(lookup,on=keys,how='left',validate='m:1',maintain_order='left',nulls_equal=True).with_columns(
            pl.coalesce('_proposed_v','v').alias('v')).drop('_proposed_v')
    return frame.with_columns((pl.col('v')!=pl.col('original_v')).fill_null(False).alias('v_repaired'))
