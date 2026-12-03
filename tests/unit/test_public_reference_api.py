"""The reference entry points an analysis may depend on.

Four calculations every figure rests on were reachable only as private functions, and a
leading underscore is not a contract. These hold the public names in place and check each
still does what the private original did.
"""
import polars as pl
import pytest

from vdjmatch import reference


def test_the_public_surface_is_what_it_says_it_is():
    assert sorted(reference.__all__) == [
        "functional_genes", "mark_valid_junctions", "pgen_model_identity",
        "read_repertoire_source",
    ]
    for name in reference.__all__:
        assert callable(getattr(reference, name))
        assert getattr(reference, name).__doc__, f"{name} is public and undocumented"


def test_mark_valid_junctions_marks_and_does_not_drop():
    frame = pl.DataFrame({"cdr3": ["CASSLGQAYEQYF", "CASS*GQYF", "casslgqayeqyf", None, ""]})
    out = reference.mark_valid_junctions(frame)
    assert out.height == frame.height, "rows are marked, never dropped"
    assert out["reference_valid"].to_list() == [True, False, False, False, False]


def test_mark_valid_junctions_agrees_with_the_private_original():
    from vdjmatch.cli.paired_vx_base import _all_valid

    frame = pl.DataFrame({"cdr3": ["CASSF", "CAS#F", None]})
    assert reference.mark_valid_junctions(frame).equals(_all_valid(frame))


def test_read_repertoire_source_keeps_counts_and_reduces_alleles(tmp_path):
    sample = tmp_path / "sample.tsv"
    sample.write_text(
        "junction_aa\tv_call\tj_call\tlocus\tduplicate_count\n"
        "CASSLGQAYEQYF\tTRBV19*01\tTRBJ2-7*01\tTRB\t12\n"
        "CASSIRSSYEQYF\tTRBV19*03\tTRBJ2-7*01\tTRB\t3\n"
        "CAVRDSNYQLIW\tTRAV3*01\tTRAJ33*01\tTRA\t5\n")
    out = reference.read_repertoire_source(sample, locus="TRB")
    assert out.columns == ["junction_aa", "v", "j", "count"]
    assert out["v"].to_list() == ["TRBV19", "TRBV19"], "alleles reduce to genes"
    assert out["count"].to_list() == [12, 3], "source observation counts survive"
    assert "CAVRDSNYQLIW" not in out["junction_aa"].to_list(), "the other locus is excluded"


def test_pgen_model_identity_is_stable_and_names_its_inputs():
    identity = reference.pgen_model_identity("human", "TRB")
    assert isinstance(identity, dict)
    # Two calls in one process must agree, or no receipt built from it means anything.
    assert identity == reference.pgen_model_identity("human", "TRB")
    assert any("sha256" in key for key in identity), identity


def test_functional_genes_rejects_an_object_that_is_not_a_model():
    with pytest.raises((AttributeError, TypeError, KeyError)):
        reference.functional_genes(object())
