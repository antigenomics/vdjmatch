"""Raw control-repertoire loading.

This module held the control-calibrated combined annotation command, which was the
kernel annotation route under another name; `vdjmatch annotate` is the VDJmatch score
alone. What remains is the raw-control reader its siblings still use.
"""
from pathlib import Path


def _raw_control(path, *, retain_missing_genes=False):
    import polars as pl
    from ..io.airr import _read_table
    from ..io.columns import validate_counts, _resolve

    raw = _read_table(path)
    validate_counts(raw)
    source_rows = raw.height
    productive = next((c for c in raw.columns if c.lower() == 'productive'), None)
    if productive:
        values = pl.col(productive).cast(pl.String).str.strip_chars().str.to_lowercase()
        if raw.filter(values.is_not_null() & ~values.is_in(['t', 'true', '1', 'f', 'false', '0'])).height:
            raise ValueError('control productive must contain AIRR true/false values')
        raw = raw.filter(values.is_in(['t', 'true', '1']).fill_null(False))
    productive_rows = raw.height
    lower = {c.lower(): c for c in raw.columns}
    sequence = next((lower[c] for c in ('junction_aa', 'cdr3aa', 'cdr3', 'cdr3_aa') if c in lower), None)
    if sequence is None:
        raise ValueError('control requires a full junction_aa or legacy cdr3aa column')
    if sequence.lower() == 'cdr3_aa' or (sequence.lower() == 'cdr3' and
            any(c in lower for c in ('v_call', 'j_call', 'sequence_id'))):
        raise ValueError('AIRR control requires junction_aa; bare CDR3 excludes anchors')
    raw = raw.with_columns(pl.col(sequence).cast(pl.String).str.strip_chars().str.to_uppercase())
    raw = raw.filter(pl.col(sequence).str.contains(r'^[ACDEFGHIKLMNPQRSTVWY]+$').fill_null(False))
    sequence_rows = raw.height
    fields = _resolve(raw)
    if retain_missing_genes:
        return raw, dict(control_source_rows=source_rows,control_productive_rows=productive_rows,control_excluded_nonproductive_rows=source_rows-productive_rows,control_excluded_invalid_sequence_rows=productive_rows-sequence_rows,control_excluded_invalid_gene_rows=0,control_valid_rows=raw.height,missing_gene_policy='retained for flagged control-event imputation')
    if not {'v', 'j'}.issubset(fields):
        raise ValueError('combined-score control requires V and J gene columns')
    v = pl.col(fields['v']).cast(pl.String).str.strip_chars().str.to_uppercase()
    j = pl.col(fields['j']).cast(pl.String).str.strip_chars().str.to_uppercase()
    valid_genes = (v.str.contains(r'^TR[AB]V[A-Z0-9/.-]+(?:\*[A-Z0-9]+)?$') &
        j.str.contains(r'^TR[AB]J[A-Z0-9/.-]+(?:\*[A-Z0-9]+)?$') &
        (v.str.slice(0, 3) == j.str.slice(0, 3)))
    if 'locus' in fields:
        declared = pl.col(fields['locus']).cast(pl.String).str.strip_chars().str.to_uppercase().replace(
            {'ALPHA': 'TRA', 'BETA': 'TRB'})
        valid_genes &= declared == v.str.slice(0, 3)
    raw = raw.filter(valid_genes.fill_null(False))
    return raw, dict(control_source_rows=source_rows, control_productive_rows=productive_rows,
        control_excluded_nonproductive_rows=source_rows - productive_rows,
        control_excluded_invalid_sequence_rows=productive_rows - sequence_rows,
        control_excluded_invalid_gene_rows=sequence_rows - raw.height,
        control_valid_rows=raw.height)

