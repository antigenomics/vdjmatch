"""Regression cases for aligned V fallback, control import and score identity."""
import json

import polars as pl
import pytest

from vdjmatch.evalue.control import raw_background, raw_gene_background
from vdjmatch.evalue.mock_reference import control_events, normalize_control
from vdjmatch.match.v_loop_model import load_v_loops, resolve_with_fallback
from vdjmatch.runner.scoring import _score_binding, _target_axis, resolve_scoring_rule


def test_missing_dv_allele_uses_the_named_gene_before_guessing():
    calls = ["TRAV14_DV4*99", "TRAV14*99", "TRAV14/DV4*01", "TRAV14*01,TRAV1-1*01"]
    alleles, inferred, counts = resolve_with_fallback(
        calls, load_v_loops(), locus="TRA", junctions=["CAVRDSNYQLIW"] * len(calls), species="human"
    )
    assert alleles.to_list() == ["TRAV14/DV4*01"] * 3 + [None]
    assert inferred.to_list() == [True, True, False, False]
    assert counts.sum() == 0


def test_control_readers_prefer_junction_and_validate_ambiguous_names(tmp_path):
    path = tmp_path / "control.tsv"
    frame = pl.DataFrame({"CDR3_AA": ["ASSIRSSYEQY"], "V_Call": ["TRBV19"], "J_Call": ["TRBJ2-7"]})
    frame.write_csv(path, separator="\t")
    for reader, source in ((raw_background, path), (raw_gene_background, path),
                           (normalize_control, frame), (control_events, frame)):
        with pytest.raises(ValueError, match="junction_aa"):
            reader(path=source) if reader is raw_background else reader(source)
    junction = "CASSIRSSYEQYF"
    frame = frame.with_columns(pl.lit(junction).alias("Junction_AA"))
    frame.write_csv(path, separator="\t")
    assert raw_background(path=path)[1]["sequence_column"] == "Junction_AA"
    assert raw_gene_background(path)[0]["cdr3"].item() == junction
    for reader in normalize_control, control_events:
        assert reader(frame)["junction_aa"].item() == junction


def test_tied_target_separator_is_lossless_inside_mhc_fields():
    targets = pl.DataFrame({"epitope": ["AAA", "BBB"], "mhc_a": ["A;B", "C"], "mhc_class": ["I", "I"]})
    combined = ";".join(_target_axis(targets)["target"])
    assert [tuple(json.loads(x)) for x in combined.split(";")] == targets.rows()


def test_calibration_binds_contact_atlas_and_human_position_weights():
    context, options, *_ = resolve_scoring_rule(species="human", locus="TRB", chains="b")
    binding = _score_binding(2, False, context=context, species="human", locus="TRB", distance_options=options)
    assets = binding["score_geometry"]["parameter_sha256"]
    assert set(assets) == {
        "contacts/imgt-aligned-v.tsv", "contacts/imgt-contact-positions.tsv",
        "trimming/human_vj_retention.tsv", "trimming/position_significance.tsv",
    }
    assert all(len(value) == 64 for value in assets.values())


def test_mouse_region_diagnostic_uses_no_human_retention(monkeypatch):
    from vdjmatch.match import regions, search_params
    from vdjmatch.match.engine import VdjdbIndex

    reference = pl.DataFrame({
        "gene": ["TRB"], "cdr3": ["CASSIRSSYEQYF"], "v": ["TRBV19"], "j": ["TRBJ2-7"],
        "epitope": ["AAA"], "species": ["MusMusculus"],
    })
    index = VdjdbIndex.build(reference, reference_population="custom")
    monkeypatch.setattr(regions, "load_retention", lambda: pytest.fail("human profiles requested"))
    hits = index.annotate(reference.select("cdr3", "v", "j"), search_params("0"), gene="TRB", region_aware=True)
    assert hits["region_score"].to_list() == [0.0]


def test_missing_template_does_not_override_an_explicit_foreign_or_multiple_gene_call():
    calls = ["TRGV1", "IGHV3-1", "TRAV1-1+TRAV2", "TRAV1-1/TRAV2", "TRBV2"]
    alleles, inferred, counts = resolve_with_fallback(
        calls, load_v_loops(), locus="TRA", junctions=["CAVRDSNYQLIW"] * len(calls), species="human"
    )
    assert alleles.null_count() == len(calls)
    assert not inferred.any() and counts.sum() == 0


def test_catalogue_tra_with_delta_v_keeps_the_declared_chain_fallback():
    model = load_v_loops()
    alleles, inferred, counts = resolve_with_fallback(
        ["TRDV1*01", None], model, locus="TRA", junctions=["CAVRDSNYQLIW"] * 2, species="human"
    )
    assert alleles[0] == alleles[1] and model[alleles[0]]["locus"] == "TRA"
    assert inferred.all() and counts[0] == counts[1] > 0
