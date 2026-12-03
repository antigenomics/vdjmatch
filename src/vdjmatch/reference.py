"""Public entry points for building a reference population and recording what it was.

Four calculations every reported table depends on were reachable only as private names,
and a leading underscore is not a contract: it can be renamed in a patch release, and a
figure that has been reproducible for a year stops being so with no changelog entry.

Each function here is the one the analysis code was already calling. The private
originals are untouched and still work; new code should use these.
"""
from __future__ import annotations

from typing import Any

__all__ = ["mark_valid_junctions", "functional_genes", "read_repertoire_source",
           "pgen_model_identity"]


def mark_valid_junctions(frame: Any) -> Any:
    """Add a boolean ``reference_valid`` column: ``cdr3`` over the twenty canonical acids.

    Rows are marked, never dropped. Which invalid rows a benchmark excludes is the
    benchmark's decision, and filtering here would make it silently for every caller.
    """
    from .cli.paired_vx_base import _all_valid

    return _all_valid(frame)


def functional_genes(model: Any) -> dict[str, list[str]]:
    """``{'v': [...], 'j': [...]}``: genes the model both supports and calls functional.

    Support means a positive choice probability, so a gene the model never recombines is
    absent even where the genomic table calls it functional.
    """
    from .cli.repertoire_exact import _functional_genes

    return _functional_genes(model)


def read_repertoire_source(path, *, locus: str, functional_genes=None, repair_v: bool = False,
                           species: str = "human", valid_aa: bool = True) -> Any:
    """Read one repertoire as the ``junction_aa``/``v``/``j``/``count`` frame a search takes.

    Alleles reduce to genes. ``functional_genes`` restricts rows to a mapping from
    :func:`functional_genes`; ``repair_v`` repairs V names absent from the reference
    rather than dropping their rows. Counts are preserved: a search over this frame counts
    source observations, not unique sequences.
    """
    from .cli.repertoire_exact import _source

    return _source(path, locus=locus, functional_genes=functional_genes, repair_v=repair_v,
                   species=species, valid_aa=valid_aa)


def pgen_model_identity(species: str, locus: str, *, source: str | None = None) -> dict:
    """A digest of the generation-probability model in use: model files and native code.

    Two runs reporting the same identity computed Pgen with the same model and the same
    compiled code; a model version string alone does not distinguish two builds.
    """
    from .evalue.mock_reference import _pgen_model_identity

    return _pgen_model_identity(species, locus, source=source)
