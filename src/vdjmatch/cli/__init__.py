"""Shared command-line argument conversion."""


def cpu_budget(value):
    """Resolve automatic CPU counts before standalone subcommand dispatch."""
    from argparse import ArgumentTypeError
    from vdjtools.cores import kernel_threads

    try:
        return kernel_threads(int(value))
    except (TypeError, ValueError) as exc:
        raise ArgumentTypeError(f"threads: {exc}") from exc


def repertoire_inputs(path, groups=()):
    """Read an enrichment manifest and resolve raw paths relative to it."""
    from pathlib import Path
    import polars as pl
    from vdjtools.io import read_metadata
    from ..io.airr import _suffix, read_table

    path = Path(path).expanduser().resolve()
    # vdjtools metadata is TSV. Preserve CSV and Parquet support for older manifests.
    frame = read_table(path) if _suffix(path) in {".csv", ".parquet", ".pq"} else read_metadata(path)
    required = {"sample_id", "path", *groups}
    if not required <= set(frame.columns) or not frame.height or frame["sample_id"].n_unique() != frame.height:
        raise ValueError("unique sample_id, path and declared FDR columns required")
    if any(frame[c].null_count() or frame[c].cast(pl.String).str.strip_chars().eq("").any() for c in required):
        raise ValueError("sample identities, paths and FDR groups cannot be missing")
    paths = [(path.parent / Path(p).expanduser()).resolve() for p in frame["path"]]
    if len(set(paths)) != len(paths):
        raise ValueError("each raw repertoire path must appear once")
    return path, frame, paths
