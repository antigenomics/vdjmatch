"""Public entry points for building a reference population and recording what it was.

Four calculations every reported table depends on were reachable only as private names,
and a leading underscore is not a contract: it can be renamed in a patch release, and a
figure that has been reproducible for a year stops being so with no changelog entry.

CLI and library callers use the same reference population and ingestion functions.
"""
from __future__ import annotations

from typing import Any

SPECIES_ALIASES = {"human": ("human", "homosapiens", "homo sapiens"),
                   "mouse": ("mouse", "musmusculus", "mus musculus")}
ORGANISMS = {alias: key for key, names in SPECIES_ALIASES.items() for alias in names}
VDJDB_SPECIES = {"human": "HomoSapiens", "mouse": "MusMusculus"}

__all__ = ["mark_valid_junctions", "functional_genes", "read_repertoire_source",
           "pgen_model_identity"]


def catalogue_organism(value: str) -> str:
    """Return VDJdb spelling for known species aliases, preserving other species."""
    return VDJDB_SPECIES.get(ORGANISMS.get(str(value).strip().lower()), value)


def catalogue_species(frame):
    """Normalize receptor organism aliases while preserving other catalogue species."""
    import polars as pl

    spelling = {value: catalogue_organism(value) for value in frame["species"].drop_nulls().unique()}
    return frame.with_columns(pl.col("species").replace(spelling))


def valid_junctions(population):
    """Select canonical junctions and optionally require source curation."""
    import polars as pl
    from .io.columns import AA_PATTERN

    valid = pl.col("cdr3").str.contains(AA_PATTERN).fill_null(False)
    if population == "curated-benchmark":
        return valid & pl.col("reference_valid").fill_null(False)
    if population != "all-valid":
        raise ValueError("unknown reference population")
    return valid


def mark_valid_junctions(frame: Any) -> Any:
    """Mark canonical junctions in reference_valid, preserving every source row."""
    return frame.with_columns(valid_junctions("all-valid").alias("reference_valid"))


def functional_genes(model: Any) -> dict[str, list[str]]:
    """``{'v': [...], 'j': [...]}``: genes the model both supports and calls functional.

    Support means a positive choice probability, so a gene the model never recombines is
    absent even where the genomic table calls it functional.
    """
    import polars as pl
    allowed={}
    for kind in ['v','j']:
        allele=kind+'_allele'
        positive=model.tables[kind+'_choice'].filter(pl.col('p')>0).select(allele).unique()
        allowed[kind]=model.genomic['genes_'+kind].filter(pl.col('functional')).join(
            positive,on=allele,how='semi')['gene'].unique().to_list()
    return allowed


def read_repertoire_source(path, *, locus: str, functional_genes=None, repair_v: bool = False,
                           species: str = "human", valid_aa: bool = True) -> Any:
    """Read one repertoire as the ``junction_aa``/``v``/``j``/``count`` frame a search takes.

    Alleles reduce to genes. ``functional_genes`` restricts rows to a mapping from
    :func:`functional_genes`; ``repair_v`` repairs V names absent from the reference
    rather than dropping their rows. Counts are preserved: a search over this frame counts
    source observations, not unique sequences.
    """
    import polars as pl
    from . import io
    frame=io.read_rearrangement(path,valid_aa=valid_aa).filter(pl.col("locus")==locus)
    frame=frame.select(pl.col('cdr3').alias('junction_aa'),
        pl.col('v','j').str.split('*').list.first(),'count')
    if repair_v:
        from .io.columns import repair_unknown_v
        frame=repair_unknown_v(frame,locus=locus,species=species)
    if functional_genes is not None:
        frame=frame.filter(pl.all_horizontal(pl.col(k).is_in(v) for k,v in functional_genes.items()))
    return frame


def pgen_model_identity(species: str, locus: str, *, source: str | None = None) -> dict:
    """A digest of the generation-probability model in use: model files and native code.

    Two runs reporting the same identity computed Pgen with the same model and the same
    compiled code; a model version string alone does not distinguish two builds.
    """
    from .evalue.mock_reference import _pgen_model_identity

    return _pgen_model_identity(species, locus, source=source)
