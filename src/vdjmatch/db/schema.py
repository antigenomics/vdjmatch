"""Normalize reference names while retaining every source metadata column.

Matching uses anchored junctions: legacy VDJdb ``cdr3`` and AIRR ``junction_aa``.
A C-starting ``cdr3_aa`` can also carry a full junction.
"""

from __future__ import annotations

import polars as pl

_VDJDB_MAP = {
    "complex_id": ("complex.id", "pair_id", "clone_id"),
    "gene": ("gene", "locus"),
    "cdr3": ("cdr3", "junction_aa"),
    "v": ("v.segm", "v_segm", "v_call", "v"),
    "j": ("j.segm", "j_segm", "j_call", "j"),
    "species": ("species",),
    "mhc_a": ("mhc.a", "mhc_allele_1"),
    "mhc_b": ("mhc.b", "mhc_allele_2"),
    "mhc_class": ("mhc.class",),
    "epitope": ("antigen.epitope", "antigen_epitope", "peptide_sequence_aa", "label"),
    "antigen_gene": ("antigen.gene", "antigen"),
    "antigen_species": ("antigen.species", "antigen_source_species"),
    "reference_id": ("reference.id", "reactivity_refs"),
    "vdjdb_score": ("vdjdb.score",),
}



def normalize_mhc_class(expr: pl.Expr) -> pl.Expr:
    """Canonicalize the two class aliases accepted in VDJdb reference files."""
    return expr.replace({"MHC-I": "MHCI", "MHC-II": "MHCII"})


def normalize_mhc_label(source):
    """Normalize MHC labels for comparison, preserving nulls and source records."""
    return source.str.strip_chars().str.to_uppercase().str.replace(r"^HLA-", "")


def _mhc_family(value: str):
    if not isinstance(value, str) or not value.strip():
        raise ValueError("MHC compatibility requires a nonempty restriction")
    selected = value.strip().upper().removeprefix("HLA-")
    ancestors = {selected[:i] for i, character in enumerate(selected) if character == ":"}
    return ancestors | {selected}, selected + ":"


def compatible_mhc_labels(labels, value: str):
    """Match normalized labels to an allele, its ancestors or its descendants."""
    family, prefix = _mhc_family(value)
    return [label is not None and (label in family or label.startswith(prefix)) for label in labels]


def mhc_compatible(column: str, value: str) -> pl.Expr:
    """Select compatible allele fields, preserving distinct sibling alleles."""
    family, prefix = _mhc_family(value)
    source = normalize_mhc_label(pl.col(column))
    return (source.is_in(family) | source.str.starts_with(prefix)).fill_null(False)


def most_specific_pmhc(order, labels):
    """Return the index of the unique tied pMHC that refines every other label."""
    import json

    candidates = {}
    for index in order:
        try:
            parsed = json.loads(labels[index])
        except (TypeError, ValueError):
            return None
        if not (isinstance(parsed, list) and len(parsed) == 4
                and all(isinstance(field, str) for field in parsed)):
            return None
        candidates.setdefault(tuple(parsed), index)
    qualified = [index for (peptide, a, b, cls), index in candidates.items() if all(
        peptide == other_peptide and cls == other_class
        and (a == other_a or a.startswith(other_a + ":"))
        and (b == other_b or b.startswith(other_b + ":"))
        for other_peptide, other_a, other_b, other_class in candidates
    )]
    return qualified[0] if len(qualified) == 1 else None


_PAIRED = {
    "TRA": {"cdr3": "cdr3.alpha", "v": "v.alpha", "j": "j.alpha"},
    "TRB": {"cdr3": "cdr3.beta", "v": "v.beta", "j": "j.beta"},
}


def _unpivot_paired(df: pl.DataFrame) -> pl.DataFrame:
    both = (pl.col("cdr3.alpha").fill_null("") != "") & (
        pl.col("cdr3.beta").fill_null("") != ""
    )
    # Retain the original wide fields, including repairs and submitted calls.
    df = df.with_row_index("__full_row")
    source_link = next((c for c in ("complex_id", *_VDJDB_MAP["complex_id"])
                        if c in df.columns and (c != "clone_id" or
                            not any(name in df.columns for name in ("record_id", "cell_id")))), None)
    if source_link:
        key = pl.col(source_link).cast(pl.String)
        declared = key.is_not_null() & ~key.is_in(["", "0"])
        # Explicit links win; physical wide rows still link otherwise missing
        # partners. A separate row namespace avoids merging legacy numeric links.
        fallback = pl.concat_str(pl.lit("__wide_row:"), pl.col("__full_row"))
        generated = df.filter(~declared.fill_null(False) & both).select(fallback.alias("key"))
        existing = df.filter(declared).select(key.alias("key"))
        if generated.join(existing, on="key", how="inner").height:
            raise ValueError("generated wide complex identity collides with a declared link")
        link = pl.when(declared).then(key).otherwise(
            pl.when(both).then(fallback).otherwise(pl.lit("0"))
        )
    else:
        link = pl.when(both).then(pl.col("__full_row") + 1).otherwise(0)
    df = df.with_columns(link.alias("complex_id"))
    parts = [
        df.with_columns(
            *[
                pl.col(src).cast(pl.String).alias(dst) if src in df.columns else pl.lit(None, dtype=pl.String).alias(dst)
                for dst, src in cols.items()
            ],
            pl.lit(gene).alias("gene"),
        )
        .filter(pl.col("cdr3").fill_null("") != "")
        .drop("__full_row")
        for gene, cols in _PAIRED.items()
    ]
    return pl.concat(parts, how="vertical")


def require_reference_anchors(frame):
    """Validate ambiguous custom fields without changing typed VDJdb observations.

    VDJdb declares its cdr3 as a junction, including noncanonical endpoints.
    Already normalized references retain the producer's validity flags.
    """
    if {"reference_valid", "reference_exclusion_reason"} <= set(frame.columns):
        return
    if {"v.segm", "j.segm", "antigen.epitope"} <= set(frame.columns):
        return
    from ..io.columns import junction_column

    # normalize() treats the canonical cdr3 as primary over its cdr3_aa alias.
    junction_column(frame, "cdr3" if "cdr3" in frame.columns else "junction_aa")
    for lane in ("alpha", "beta"):
        junction_column(frame, "junction_aa_" + lane)


def normalize(df: pl.DataFrame, *, source_curation: bool = True) -> pl.DataFrame:
    """Add canonical matching fields without discarding source fields or identifiers."""
    if "junction_aa" in df.columns:
        df = df.with_columns(pl.col("junction_aa").alias("cdr3"))
    elif "cdr3_aa" in df.columns and "cdr3" not in df.columns:
        from ..io.columns import require_anchors
        require_anchors(df, "cdr3_aa")
        df = df.with_columns(pl.col("cdr3_aa").alias("cdr3"))
    if "cdr3" not in df.columns:
        require_reference_anchors(df)
        aliases = []
        headers = {name.lower(): name for name in df.columns}
        for side in ("alpha", "beta"):
            for field, names in (("cdr3", ("junction_aa", "cdr3_aa", "cdr3")),
                                 ("v", ("v_call", "v")), ("j", ("j_call", "j"))):
                canonical = f"{field}.{side}"
                source = next((headers[f"{name}_{side}"] for name in names if f"{name}_{side}" in headers), None)
                if source and (canonical not in df.columns or source.lower() == f"junction_aa_{side}"):
                    aliases.append(pl.col(source).alias(canonical))
        df = df.with_columns(aliases)
        if any(c in df.columns for c in ("cdr3.alpha", "cdr3.beta")):
            df = df.with_columns(*[pl.lit("").alias(c) for c in ("cdr3.alpha", "cdr3.beta")
                                   if c not in df.columns])
            df = _unpivot_paired(df)
    if not any(c in df.columns for c in ("cdr3", "junction_aa")):
        raise ValueError(
            "reference requires VDJdb cdr3 or AIRR junction_aa; bare cdr3_aa has no anchors"
        )
    if not any(c in df.columns for c in ("gene", "locus")):
        raise ValueError("reference requires gene/locus")
    if not any(
        c in df.columns
        for c in (
            "epitope",
            "antigen.epitope",
            "antigen_epitope",
            "peptide_sequence_aa",
            "label",
        )
    ):
        raise ValueError("reference requires peptide annotation (epitope)")
    exprs = []
    for canon, aliases in _VDJDB_MAP.items():
        if canon not in df.columns:
            # Rich releases pair observations by record/cell identity; clone_id
            # there is retained clonotype metadata, not a receptor pair link.
            if canon == "complex_id" and any(c in df.columns for c in ("record_id", "cell_id")):
                aliases = tuple(c for c in aliases if c != "clone_id")
            src = next((s for s in aliases if s in df.columns), None)
            exprs.append(
                pl.col(src).alias(canon)
                if src
                else pl.lit(None, dtype=pl.String).alias(canon)
            )
    df = df.with_columns(exprs).with_columns(pl.col("cdr3").cast(pl.String).str.to_uppercase())
    if "label" not in df.columns:
        df = df.with_columns(pl.col("epitope").cast(pl.String).str.to_uppercase())
    if df.filter(
        pl.any_horizontal(
            *(
                pl.col(c).is_null() | (pl.col(c).cast(pl.String).str.strip_chars() == "")
                for c in ("gene", "epitope")
            )
        )
    ).height:
        raise ValueError("reference has missing junction, locus or peptide annotation")
    if df.filter(~pl.col("gene").is_in(["TRA", "TRB"])).height:
        raise ValueError("VDJdb reference supports only TRA/TRB loci")
    if (
        "reactivity_value" in df.columns
        and "vdjdb.score" not in df.columns
        and df["vdjdb_score"].null_count() == df.height
    ):
        df = df.with_columns(
            pl.when(
                (pl.col("reactivity_readout") == "confidence")
                & (pl.col("reactivity_unit") == "vdjdb.score")
            )
            .then(pl.col("reactivity_value"))
            .otherwise(None)
            .alias("vdjdb_score")
        )
    junction_valid = (
        pl.col("cdr3").is_not_null()
        & pl.col("cdr3").cast(pl.String).str.contains(r"^[ACDEFGHIKLMNPQRSTVWY]+$")
    ).fill_null(False)
    # Source-defined curation, never a motif/length screen on natural receptors.
    # Retain excluded observations for provenance; all matching routes use this flag.
    reason = (
        pl.when(pl.lit(source_curation) & (pl.col("epitope").str.strip_chars().str.to_uppercase() == "KLGGALQAK"))
        .then(pl.lit("KLGGALQAK_artifact"))
        .when(pl.lit(source_curation) & pl.col("reference_id").cast(pl.String).str.contains(r"(?:^|[^0-9])40498839(?:[^0-9]|$)").fill_null(False))
        .then(pl.lit("engineered_phage_library_PMID40498839"))
        .when(~junction_valid).then(pl.lit("invalid_junction"))
        .otherwise(pl.lit(None, dtype=pl.String))
    )
    df = df.with_columns(reason.alias("reference_exclusion_reason")).with_columns(
        pl.col("reference_exclusion_reason").is_null().alias("reference_valid")
    )
    df = df.with_columns(
        normalize_mhc_class(pl.col("mhc_class"))
    )
    # Declared pair links outrank inferred observation links. Record IDs may be
    # independent chain identities, particularly after VdjdbIndex expansion.
    identity = (
        "record_id" if "record_id" in df.columns
        else "cell_id" if "cell_id" in df.columns else None
    )
    complex_key = pl.col("complex_id").cast(pl.String)
    declared = complex_key.is_not_null() & ~complex_key.is_in(["", "0"])
    link = pl.when(declared).then(complex_key).otherwise(pl.lit("0"))
    if identity:
        if (
            df[identity].null_count()
            or df.filter(pl.col(identity).cast(pl.String) == "").height
        ):
            raise ValueError(f"reference has missing {identity}")
        if df.select(identity, "gene").n_unique() != df.height:
            raise ValueError(f"reference has duplicate ({identity}, gene) identities")
        known = pl.when(declared).then(complex_key).otherwise(None).drop_nulls()
        declared_count = known.n_unique().over(identity)
        if df.filter(declared_count > 1).height:
            raise ValueError(f"reference has conflicting complex links within {identity}")
        paired = pl.col("gene").eq("TRA").any().over(identity) & pl.col("gene").eq(
            "TRB"
        ).any().over(identity)
        missing_pair = ~declared.fill_null(False) & paired
        # Zero is a valid source observation ID, but the complex field reserves
        # it for unpaired rows. Keep the source ID and namespace its pair link.
        observation_key = pl.col(identity).cast(pl.String)
        inferred_key = pl.when(observation_key == "0").then(
            pl.lit(f"__{identity}:0")
        ).otherwise(observation_key)
        # Inferred record/cell keys must not silently merge another declared pair.
        unresolved = df.filter(missing_pair & (declared_count == 0)).select(
            inferred_key.alias("key"), observation_key.alias("observation")
        ).unique()
        if unresolved.group_by("key").agg(pl.col("observation").n_unique()).filter(
            pl.col("observation") > 1
        ).height:
            raise ValueError("inferred complex identities collide between observations")
        unresolved = unresolved.select("key").unique()
        existing = df.filter(declared).select(complex_key.alias("key")).unique()
        if unresolved.join(existing, on="key", how="inner").height:
            raise ValueError("inferred complex identity collides with a declared link")
        link = pl.when(declared).then(complex_key).otherwise(
            pl.when(paired)
            .then(pl.coalesce(known.first().over(identity), inferred_key))
            .otherwise(pl.lit("0"))
        )
        if "record_id" not in df.columns:
            df = df.with_columns(pl.col(identity).alias("record_id"))
    links = df.select(link.alias("complex_id"))["complex_id"]
    # Legacy integer IDs stay integers when conversion is lossless. Meaningful
    # string IDs (including e.g. "01") are preserved rather than coerced to zero.
    integers = links.cast(pl.Int64, strict=False)
    if integers.null_count() == 0 and integers.cast(pl.String).equals(links):
        links = integers
    df = df.with_columns(links)
    if df.filter(
        pl.col("vdjdb_score").is_not_null()
        & (pl.col("vdjdb_score").cast(pl.String) != "")
        & pl.col("vdjdb_score").cast(pl.Int64, strict=False).is_null()
    ).height:
        raise ValueError("reference has invalid VDJdb confidence score")
    return df.with_columns(
        pl.col("vdjdb_score").cast(pl.Int64, strict=False).fill_null(0)
    )
