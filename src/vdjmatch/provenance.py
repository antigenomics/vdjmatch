"""A sidecar receipt: which build and which catalogue produced a table.

``<prefix>.params.json`` records the scorer settings, which answers *what rule was
applied* and not *to what, by which build*. Months later that is the question a table
raises, and a scorer parameter alone does not distinguish two builds of one version.

:func:`stamp` writes ``<table>.provenance.json``; :func:`check` reports how the installed
stack differs from the one that wrote it. It records, never enforces: whether a difference
invalidates a comparison is the caller's decision.
"""
from __future__ import annotations

import json
import sys
from datetime import datetime, timezone
from pathlib import Path

__all__ = ["stamp", "read", "check", "stack", "seqtree_native", "vdjtools_binary"]

_DEPENDENCIES = ("seqtree", "vdjtools", "arda-mapper", "polars", "scipy")


def seqtree_native():
    """Identify the installed binary behind the public Index for receipts and capability checks."""
    from inspect import getmodule
    from seqtree import Index

    return getmodule(Index)


def vdjtools_binary():
    """Hash the installed extension without importing private implementation modules."""
    from importlib.machinery import EXTENSION_SUFFIXES
    from importlib.metadata import files

    binaries = [p.locate() for p in files("vdjtools") or ()
                if p.parts[0] == "vdjtools" and p.name.endswith(tuple(EXTENSION_SUFFIXES))]
    if len(binaries) != 1:
        raise RuntimeError("expected one installed vdjtools extension for the native receipt")
    return binaries[0]


def stack() -> dict[str, str]:
    """This package and every dependency a result depends on.

    A dependency that is absent is recorded as absent rather than omitted: a missing key
    cannot be told from a receipt written before that key existed.
    """
    import importlib.metadata as metadata

    from . import __version__

    out = {"vdjmatch": __version__}
    for name in _DEPENDENCIES:
        try:
            out[name] = metadata.version(name)
        except metadata.PackageNotFoundError:
            out[name] = "absent"
    return out


def stamp(path, *, command: str | list[str] | None = None, reference=None,
          columns: list[str] | None = None, extra: dict | None = None) -> dict:
    """Write ``<path>.provenance.json`` beside an output table and return its contents.

    ``command`` defaults to this process's argv. ``reference`` may be the reference
    archive, whose SHA-256 is then recorded: a tag names a release, a digest names bytes.
    """
    record = {"written": datetime.now(timezone.utc).isoformat(timespec="seconds"),
              "software": stack(),
              "command": command if command is not None else list(sys.argv)}
    if reference is not None:
        record["reference"] = _reference_identity(reference)
    if columns is not None:
        record["columns"] = list(columns)
    if extra:
        record.update(extra)
    target = Path(str(path) + ".provenance.json")
    target.parent.mkdir(parents=True, exist_ok=True)
    target.write_text(json.dumps(record, indent=2, sort_keys=True) + "\n")
    return record


def _reference_identity(reference) -> dict:
    from .db.cache import sha256
    from .db.vdjdb import reference_tag

    identity: dict[str, str] = {"tag": reference_tag()}
    path = Path(reference)
    if path.is_file():
        identity["path"] = str(path)
        identity["sha256"] = sha256(path)
        # The file on disk wins over the configured default: a published cache entry
        # carries the release it actually came from.
        record = path.parent / "release.json"
        if record.is_file():
            try:
                identity["tag"] = json.loads(record.read_text())["tag"]
            except (ValueError, KeyError):
                pass
    return identity


def read(path) -> dict:
    """The receipt written beside ``path``."""
    return json.loads(Path(str(path) + ".provenance.json").read_text())


def check(path) -> dict[str, tuple[str, str]]:
    """``{component: (recorded, installed)}``; empty when the stack matches.

    Not an exception: a patch bump in a plotting dependency and a different native search
    core are not the same event, and only the caller knows which matters.
    """
    recorded = read(path).get("software", {})
    installed = stack()
    return {name: (was, installed.get(name, "absent"))
            for name, was in recorded.items() if installed.get(name, "absent") != was}
