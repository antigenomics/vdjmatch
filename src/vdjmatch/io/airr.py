"""Read source-aware single-chain and linked-cell query repertoires."""

from __future__ import annotations

import os
from pathlib import Path

import polars as pl

from . import columns


def _suffix(path):
    return (path.with_suffix("") if path.suffix.lower() == ".gz" else path).suffix.lower()


def table_schema(path: str | os.PathLike) -> pl.Schema:
    """Inspect raw columns, including typed Parquet and header-only text tables."""
    path = Path(path)
    suffix = _suffix(path)
    if suffix in {".parquet", ".pq"}:
        return pl.scan_parquet(path).collect_schema()
    return pl.scan_csv(path, separator="," if suffix == ".csv" else "\t",
                       infer_schema_length=0).collect_schema()


def read_table(path: str | os.PathLike, *, columns=None) -> pl.DataFrame:
    """Read raw repertoire rows with source strings, typed Parquet and optional projection."""
    path = Path(path)
    if columns is None:
        # vdjtools has no eager raw reader. Avoid stream setup for whole-table reads.
        suffix = _suffix(path)
        if suffix in {".parquet", ".pq"}:
            return pl.read_parquet(path)
        return pl.read_csv(path, separator="," if suffix == ".csv" else "\t", infer_schema_length=0)
    from vdjtools.io import iter_table_batches

    batches = list(iter_table_batches(path, columns=columns))
    if batches:
        return pl.concat(batches, rechunk=False)
    # vdjtools yields no batches for an empty table. Keep its header and dtypes.
    return pl.DataFrame(schema=table_schema(path)).select(columns)


# Compatibility for callers of the old private table reader.
_read_table = read_table


def _read_pair(queries, reference):
    """Reuse an explicit self-reference without changing its independent ID defaults."""
    q = queries if isinstance(queries, pl.DataFrame) else read_table(queries)
    if reference is None or isinstance(reference, pl.DataFrame):
        return q, reference
    if not isinstance(queries, pl.DataFrame) and os.fspath(queries) == os.fspath(reference):
        return q, q
    return q, read_table(reference)


def _is_wide(raw):
    return any(c.lower() in columns.WIDE_SEQUENCES for c in raw.columns)


def _unique_id(raw, name):
    ids = raw[name]
    if ids.null_count() or ids.cast(pl.String).str.strip_chars().eq("").any():
        raise ValueError(f"{name} must be nonempty and non-null")
    if ids.n_unique() != raw.height:
        raise ValueError(f"{name} must be unique")


def _annotation_frame(raw, *, source="auto", sequence_convention=None):
    """Adapt supported raw rows without filtering or dropping source metadata."""
    names = {c.lower(): c for c in raw.columns}
    wide = _is_wide(raw)
    reserved = {"source_query_id", "source_sequence_id", "source_clone_id", "source_pair_id", "_population", "_service_query_id"}
    if reserved & names.keys():
        raise ValueError(f"input contains reserved identity fields: {sorted(reserved & names.keys())}")
    if wide:
        if "junction_aa" in names or "cdr3" in names or "cdr3_aa" in names:
            raise ValueError("ambiguous mixed long and wide sequence columns")
        for lane in ("alpha", "beta"):
            alias = names.get("cdr3_aa_" + lane) or names.get("cdr3_" + lane)
            if alias and "junction_aa_" + lane not in names:
                if sequence_convention == "cdr3":
                    raise ValueError("bare CDR3 input cannot be matched without a supplied junction_aa")
                columns.require_anchors(raw, alias)
                names["junction_aa_" + lane] = alias
        if not {"junction_aa_alpha", "junction_aa_beta"} <= names.keys():
            raise ValueError("wide input requires junction_aa_alpha and junction_aa_beta; no anchors are fabricated")
        for identity in ("query_id", "sequence_id"):
            if identity in raw.columns:
                raw = raw.with_columns(pl.col(identity).alias("source_" + identity))
        if "query_id" in raw.columns:
            _unique_id(raw, "query_id")
    found = columns._resolve(raw) if wide else columns._query_fields(raw, source, sequence_convention)
    # A cell barcode and a clonotype ID can legitimately name different units.
    # Only alternate spellings of the requested clone ID must agree.
    links = [names[c] for c in ("clone_id", "cloneid") if c in names]
    if not links and "pair_id" in found:
        links = [found["pair_id"]]
    if links:
        chosen = pl.col(links[0]).cast(pl.String)
        for other in links[1:]:
            if raw.select((~chosen.eq_missing(pl.col(other).cast(pl.String))).any()).item():
                raise ValueError("conflicting pair/clone identity aliases")
        raw = raw.with_columns(chosen.alias("clone_id"))
    if "pair_id" in found:
        raw = raw.with_columns(pl.col(found["pair_id"]).cast(pl.String).alias("pair_id"))
    if wide:
        if "clone_id" not in raw.columns:
            raw = raw.with_columns(
                (pl.col("query_id").cast(pl.String) if "query_id" in raw.columns else
                 pl.int_range(pl.len()).cast(pl.String)).alias("clone_id")
            )
        if "pair_id" not in raw.columns:
            raw = raw.with_columns(pl.col("clone_id").alias("pair_id"))
        _unique_id(raw, "pair_id")
        row_column = "_vdjmatch_input_row"
        if row_column in raw.columns:
            raise ValueError(f"input reserves {row_column}")
        raw = raw.with_row_index(row_column)
        lanes = []
        for offset, (lane, locus) in enumerate((("alpha", "TRA"), ("beta", "TRB"))):
            expressions = [pl.col(names["junction_aa_" + lane]).cast(pl.String).alias("junction_aa"),
                           pl.lit(locus).alias("locus"),
                           (pl.col(row_column) * 2 + offset).alias("query_id")]
            for gene in ("v", "j"):
                name = names.get(gene + "_call_" + lane) or names.get(gene + "_" + lane)
                expressions.append((pl.col(name).cast(pl.String) if name else
                                    pl.lit(None, dtype=pl.String)).alias(gene + "_call"))
            if "sequence_id_" + lane in names:
                expressions.append(pl.col(names["sequence_id_" + lane]).cast(pl.String).alias("sequence_id"))
            lanes.append(raw.with_columns(expressions))
        raw = pl.concat(lanes, how="diagonal_relaxed").sort("query_id").drop(row_column)
    else:
        expressions = [pl.col(found["cdr3"]).cast(pl.String).alias("junction_aa")]
        for gene in ("v", "j"):
            expressions.append((pl.col(found[gene]).cast(pl.String) if gene in found else
                                pl.lit(None, dtype=pl.String)).alias(gene + "_call"))
        locus = pl.col(found["locus"]).cast(pl.String) if "locus" in found else (
            pl.col(found["v"]).cast(pl.String).str.strip_chars().str.to_uppercase().str.extract(
                r"^(TRA|TRB|TRG|TRD|IGH|IGK|IGL)V", 1) if "v" in found else
            pl.lit(None, dtype=pl.String))
        expressions.append(locus.str.to_uppercase().alias("locus"))
        raw = raw.with_columns(expressions)
        if "query_id" not in raw.columns:
            raw = raw.with_row_index("query_id")
        _unique_id(raw, "query_id")
    if wide:
        columns._query_fields(raw, source, sequence_convention)
    return raw


def normalize_annotation_input(path: str | os.PathLike, *, source="auto", sequence_convention=None):
    """Return canonical raw long rows and ingestion diagnostics, without dropping rows.

    AIRR and simple junction tables retain source columns, identities and metadata.
    Wide ``junction_aa_alpha/beta`` rows expand to TRA/TRB rows in input order;
    original wide IDs remain in ``source_query_id``/``source_sequence_id`` and
    computational chain IDs are unique row offsets. Missing chains remain present.
    Explicit pair/cell links take priority over clone IDs and identify one wide pair
    each; omitted links use the
    supplied unique query ID or source row offset. No anchors are fabricated.
    ``source_rows`` counts physical input rows; ``input_rows`` and sequence
    diagnostics count expanded chain rows, and ``output_rows`` counts raw rows
    returned, including missing/invalid sequences.
    """
    original = read_table(path)
    raw = _annotation_frame(original, source=source, sequence_convention=sequence_convention)
    _, report = columns.normalize_query(raw, source="airr", return_report=True)
    wide = _is_wide(original)
    original_names = {c.lower() for c in original.columns}
    report.update(source_rows=original.height, output_rows=raw.height,
                  wide_input=wide,
                  paired_input=wide or bool(original_names & {
                      "pair_id", "cell_id", "clone_id", "cloneid", "complex.id"}))
    return raw, report


def _read_query(path, *, valid_aa, source, sequence_convention, raw=None, default_locus=None):
    raw = read_table(path) if raw is None else raw
    if default_locus is not None:
        if default_locus not in ("TRA", "TRB") or _is_wide(raw):
            raise ValueError("a locus hint requires a single-chain TRA/TRB query table")
        if "locus" not in columns._resolve(raw):
            raw = raw.with_columns(pl.lit(default_locus).alias("locus"))
    if _is_wide(raw):
        raw = _annotation_frame(raw, source=source, sequence_convention=sequence_convention)
        return columns.normalize_query(raw, valid_aa=valid_aa, source="airr", return_report=True)
    if "query_id" not in raw.columns:
        raw = raw.with_row_index("query_id")
    from vdjtools import io as repertoire_io

    fields = columns._resolve(raw)
    headers = {c.lower() for c in raw.columns}
    canonical = {"junction_aa", "v_call", "j_call"} <= headers
    in_memory = isinstance(path, pl.DataFrame)
    if in_memory and canonical and source in {"auto", "airr"}:
        # Match the AIRR and AIRR Cell file readers' distinct missing-value rules.
        cell = "cell_id" in headers
        missing = ["", "NA", "None"] if cell else ["", "."]
        aa = fields["cdr3"]
        raw = raw.with_columns(pl.col(aa).cast(pl.String).replace(missing, None))
        if cell and "sequence_id" not in raw.columns:
            raw = raw.with_columns(pl.lit(None, dtype=pl.String).alias("sequence_id"))
        elif not cell:
            names = {c.lower(): c for c in raw.columns}
            nt = next((names[c] for c in ("junction_nt", "junction", "cdr3_nt", "cdr3") if c in names), None)
            if nt:
                dna = pl.col(nt).cast(pl.String).replace(missing, None).alias("junction_nt")
                repertoire_io.schema.normalize_nt_frame(raw.select(dna))
    custom = (in_memory or source in {"custom", "legacy"} or _suffix(Path(path)) == ".csv" or
              ("cdr3" in fields and not canonical))
    try:
        fmt = "custom" if custom else repertoire_io.sniff_format(path)
    except ValueError:
        fmt = "custom"
    if fmt == "custom":
        frame = raw
    elif fmt == "airr_cell":
        from vdjtools.sc import read_airr_cell

        frame = read_airr_cell(path)
    elif fmt in {"airr", "arda"}:
        frame = repertoire_io.read_airr(path, collapse=False)
    elif fmt == "mitcr":
        frame = repertoire_io.read_mitcr(path, collapse=False)
    else:
        frame = repertoire_io.read(path, fmt=fmt)
    if frame.height != raw.height:
        raise ValueError("upstream reader changed row count; original query identity cannot be preserved")
    if fmt != "custom":
        # The canonical readers derive loci, default counts and may cast IDs.
        # Restore source identities and supplied counts before strict validation.
        keep = ("pair_id", "count", "v", "j", "locus") if fmt in {
            "airr", "airr_cell", "arda", "vdjtools"
        } else ("pair_id", "count")
        originals = {key: raw[fields[key]] for key in keep if key in fields}
        if fmt == "airr_cell" and "count" not in fields:
            originals["count"] = pl.lit(1, dtype=pl.Int64)
        discard = {name for key in originals for name in columns.ALIASES[key]}
        if "locus" not in fields:
            discard.add("locus")
        ids = ("query_id", "sequence_id", "clone_id", "cloneid", "clonotype_id")
        frame = frame.drop(discard, strict=False).with_columns(
            *(raw[c] for c in ids if c in raw.columns), **originals)
    return columns.normalize_query(frame, valid_aa=valid_aa, source=source,
                                   sequence_convention=sequence_convention, return_report=True)


def read_rearrangement(
    path: str | os.PathLike,
    dedup: bool = False,
    valid_aa: bool = True,
    *,
    source: str = "auto",
    sequence_convention: str | None = None,
    return_report: bool = False,
    locus: str | None = None,
    raw: pl.DataFrame | None = None,
):
    """Read original query rows with stable IDs; explicitly request key deduplication.

    ``dedup=True`` sums counts per junction/V/J/locus/pair and retains original
    identities as ``query_ids`` and (when supplied) ``sequence_ids`` lists.
    ``return_report=True`` returns ``(frame, ingestion_counts)``.
    ``locus`` supplies a TRA/TRB hint only when the input has no locus/chain field.
    ``raw`` may supply the already-read rows of ``path`` in original order.
    Producer-specific vdjtools readers still use ``path`` for conversion.
    """
    df, report = _read_query(
        path, valid_aa=valid_aa, source=source, sequence_convention=sequence_convention,
        default_locus=locus, raw=raw,
    )
    if dedup:
        ids = [c for c in ("query_id", "sequence_id") if c in df.columns]
        df = df.group_by("cdr3", "v", "j", "locus", "pair_id", maintain_order=True).agg(
            pl.col("count").sum(), *[pl.col(c).alias(c + "s") for c in ids]
        )
    report["output_rows"] = df.height
    report["deduplicated_rows"] = report["retained_rows"] - df.height
    if locus is not None:
        report["locus_hint"] = locus
    return (df, report) if return_report else df


def read_cell(
    path: str | os.PathLike | pl.DataFrame,
    link: str | None = None,
    valid_aa: bool = True,
    *,
    source: str = "auto",
    sequence_convention: str | None = None,
    ambiguity: str = "error",
    return_report: bool = False,
):
    """Pair TRA/TRB rows in first-cell order, preserving chain IDs and counts.

    Pass a path for producer conversion or an in-memory AIRR/junction frame.
    ``link`` selects the original linkage column. Multiple rows for one cell/locus
    raise by default; ``ambiguity='first'`` explicitly selects the first. Missing
    chains have typed null fields and ``pair_status='missing_alpha'/'missing_beta'``.
    Wide ``junction_aa_alpha/beta`` input also retains wholly missing pairs and
    exposes original wide IDs as ``source_query_ida/b``/``source_sequence_ida/b``.
    """
    if ambiguity not in {"error", "first"}:
        raise ValueError("ambiguity must be 'error' or 'first'")
    raw = path if isinstance(path, pl.DataFrame) else read_table(path)
    wide_input = _is_wide(raw)
    if wide_input:
        raw = _annotation_frame(raw, source=source, sequence_convention=sequence_convention)
    elif link == "clone_id" and "clone_id" not in raw.columns:
        original = columns._resolve(raw).get("pair_id")
        if original is not None:
            raw = raw.with_columns(pl.col(original).cast(pl.String).alias("clone_id"))
    if link is not None:
        if link not in raw.columns:
            raise ValueError(f"link column {link!r} is absent")
        if "query_id" in raw.columns and raw["query_id"].n_unique() != raw.height:
            raise ValueError("query_id must be unique when selecting custom cell linkage")
        raw = raw.with_columns(pl.col(link).cast(pl.String).alias("pair_id"))
    if wide_input:
        df, report = columns.normalize_query(raw, valid_aa=valid_aa, source="airr", return_report=True)
    else:
        df, report = _read_query(path, valid_aa=valid_aa, source=source,
                                 sequence_convention=sequence_convention, raw=raw)
    if df["pair_id"].null_count() or df.filter(pl.col("pair_id") == "").height:
        raise ValueError("every retained cell row requires a nonempty cell/clone link")
    if df.filter(~pl.col("locus").is_in(["TRA", "TRB"]).fill_null(False)).height:
        raise ValueError(
            "paired TCR input requires a TRA or TRB locus for every retained row"
        )
    fields = ["cdr3", "v", "j", "count", "query_id"]
    fields.extend(c for c in ("sequence_id", "source_query_id", "source_sequence_id",
                             "clone_id", "cloneid", "clonotype_id") if c in df.columns)
    chains = [(pl.col("locus") == locus, suffix) for locus, suffix in (("TRA", "a"), ("TRB", "b"))]
    wide = df.group_by("pair_id", maintain_order=True).agg(
        *(pl.col(c).filter(mask).first().alias(c + suffix) for mask, suffix in chains for c in fields),
        *(mask.sum().alias("n" + suffix) for mask, suffix in chains),
    )
    n_ambiguous = (wide["na"] > 1).sum() + (wide["nb"] > 1).sum()
    if n_ambiguous and ambiguity == "error":
        raise ValueError(
            f"ambiguous cell input: {n_ambiguous} cell/locus groups have multiple chains"
        )
    wide = wide.drop("na", "nb")
    if wide_input:
        # A wholly missing wide pair survives even when neither chain was retained.
        links = raw.select("pair_id").unique(maintain_order=True)
        wide = links.join(wide, on="pair_id", how="left", maintain_order="left")
    wide = wide.with_row_index("query_id").with_columns(
        pl.when(pl.col("cdr3a").is_null())
        .then(pl.lit("missing_alpha"))
        .when(pl.col("cdr3b").is_null())
        .then(pl.lit("missing_beta"))
        .otherwise(pl.lit("paired"))
        .alias("pair_status")
    )
    report.update(
        output_rows=wide.height,
        ambiguous_cell_locus_groups=n_ambiguous,
        selected_chain_rows=2 * wide.height - wide["cdr3a"].null_count() - wide["cdr3b"].null_count(),
    )
    return (wide, report) if return_report else wide


def read_tcrvdb(
    path: str | os.PathLike, valid_aa: bool = True, *, return_report: bool = False
):
    """TCRvdb wide-form CSV: α/β CDR3s in one row. → ``cdr3a, va, ja, cdr3b, vb, jb,
    epitope, mhc`` (epitope/mhc kept as ground-truth labels for benchmarking)."""
    df = read_table(path)
    columns.validate_counts(df)
    if "query_id" not in df.columns:
        df = df.with_row_index("query_id")
    cols = {c.lower(): c for c in df.columns}
    g = lambda *names: next((cols[n] for n in names if n in cols), None)  # noqa: E731
    sel = {
        "cdr3a": g("cdr3_alpha_aa"),
        "va": g("trav"),
        "ja": g("traj"),
        "cdr3b": g("cdr3_beta_aa"),
        "vb": g("trbv"),
        "jb": g("trbj"),
        "epitope": g("epitope_aa", "antigen.epitope", "epitope"),
        "mhc": g("hla_short", "hla_long", "mhc.a"),
    }
    out = df.select(
        [pl.col(src).alias(dst) for dst, src in sel.items() if src is not None]
        + [pl.col(c) for c in ("query_id", "sequence_id", "pair_id") if c in df.columns]
    )
    if not {"cdr3a", "cdr3b"} <= set(out.columns):
        raise ValueError("TCRvdb input requires alpha and beta amino-acid columns")
    out = out.with_columns(
        pl.col("cdr3a").str.strip_chars().str.to_uppercase(),
        pl.col("cdr3b").str.strip_chars().str.to_uppercase(),
    )
    out, report = columns._filter_sequences(out, ("cdr3a", "cdr3b"), valid_aa)
    report["output_rows"] = out.height
    return (out, report) if return_report else out


def iter_rearrangement(path, *, batch_size=65536, valid_aa=True, source='auto',
                       sequence_convention=None, return_report=False):
    """Yield source-normalized rows with file-wide positional query IDs.

    AIRR, native vdjtools, MiTCR/tcR and simple junction tables are supported.
    Rows are not collapsed; pairing, supplied-ID uniqueness, gene imputation and
    deduplication across batches belong to the downstream whole-sample reducer.
    Wide paired tables must first be exported as long AIRR rows. No frequencies
    are calculated from chunk totals. Memory is bounded by parser/batch buffers
    rather than the full sample; retaining yielded frames defeats this bound.
    """
    from vdjtools.io import iter_table_batches

    offset = 0
    for raw in iter_table_batches(path, batch_size=batch_size):
        size = raw.height
        if _is_wide(raw):
            raise ValueError('streaming requires long rows; export wide pairs as long AIRR')
        names = {c.lower().lstrip('#'): c for c in raw.columns}
        if 'query_id' not in raw.columns:
            raw = raw.with_row_index('query_id', offset=offset)
        offset += size
        if 'junction_aa' not in names and 'cdr3.amino.acid.sequence' in names:
            from vdjtools.io.convert import mitcr_junction_expressions

            raw = raw.with_columns(mitcr_junction_expressions(raw.columns))
        elif 'junction_aa' not in names and 'cdr3aa' in names:
            raw = raw.with_columns(pl.col(names['cdr3aa']).alias('junction_aa'))
        frame, report = columns.normalize_query(raw, valid_aa=valid_aa, source=source,
            sequence_convention=sequence_convention, return_report=True)
        report.update(output_rows=frame.height, deduplicated_rows=0)
        yield (frame, report) if return_report else frame
