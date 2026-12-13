"""Cross-command checks for junction declarations and receptor species."""

import polars as pl
import pytest

from vdjmatch import db
from vdjmatch.cli.__main__ import main
from vdjmatch.cli.search import _sequences
from vdjmatch.db.schema import require_reference_anchors
from vdjmatch.io.airr import _annotation_frame
from vdjmatch.io.columns import junction_column


def test_custom_reference_wide_fields_and_species(tmp_path):
    path = tmp_path / "custom.tsv"
    pl.DataFrame({
        "junction_aa_alpha": ["CAVF"], "cdr3_aa_alpha": ["AV"],
        "cdr3_beta": ["CASSF"], "v_call_beta": ["TRBV1*02"],
        "j_call_alpha": ["TRAJ1"], "epitope": ["AAA"], "species": ["Mouse"],
    }).write_csv(path, separator="\t")
    rows = db.load(path, species="Mus musculus").sort("gene")
    assert rows["cdr3"].to_list() == ["CAVF", "CASSF"]
    assert rows["v"].to_list() == [None, "TRBV1*02"]
    assert rows["j"].to_list() == ["TRAJ1", None]
    assert rows["species"].to_list() == ["MusMusculus"] * 2
    assert rows["complex_id"].n_unique() == 1
    assert db.load(path, species="human").is_empty()


def test_reference_preserves_nonstandard_species_and_guard(tmp_path):
    path = tmp_path / "custom.tsv"
    data = pl.DataFrame({"gene": ["TRB"], "epitope": ["AAA"], "cdr3": ["CASSF"]})
    data.write_csv(path, separator="\t")
    with pytest.raises(ValueError, match="no receptor species"):
        db.load(path, species="human")
    data.with_columns(pl.lit("MacacaMulatta").alias("species")).write_csv(path, separator="\t")
    assert db.load(path, species="MacacaMulatta").height == 1


@pytest.mark.parametrize("column", ["cdr3", "cdr3_aa", "cdr3_aa_alpha", "cdr3_beta"])
def test_reference_and_query_check_ambiguous_junctions(column):
    data = pl.DataFrame({column: ["ASS"]})
    with pytest.raises(ValueError, match="anchors"):
        require_reference_anchors(data)
    with pytest.raises(ValueError, match="anchors"):
        junction_column(data, column)
    lane = next((s for s in ("_alpha", "_beta") if column.endswith(s)), "")
    declared = "junction_aa" + lane
    full = data.with_columns(pl.lit("CASSF").alias(declared))
    require_reference_anchors(full)
    assert junction_column(full, column) == declared


def test_search_respects_explicit_junction_and_generic_sequence(tmp_path):
    path = tmp_path / "raw.tsv"
    pl.DataFrame({"cdr3": ["ASS"], "junction_aa": ["CASSF"], "aa": ["ASS"]}).write_csv(
        path, separator="\t")
    assert _sequences(path, "cdr3", "query").to_list() == ["CASSF"]
    assert _sequences(path, "aa", "query").to_list() == ["ASS"]


def test_unknown_v_call_does_not_invent_locus():
    data = pl.DataFrame({"cdr3": ["CASSF", "CAVF"], "v": ["UNKNOWN", "trav1"]})
    assert _annotation_frame(data)["locus"].to_list() == [None, "TRA"]


def test_precursor_alias_cannot_bypass_species_check():
    with pytest.raises(SystemExit, match="--organism mouse"):
        main(["precursor", "--vdjdb", "--species", "mouse", "-o", "/dev/null"])


def test_first_hit_replication_keeps_mhc_restrictions_separate(tmp_path, capsys):
    query = tmp_path / "query.tsv"
    query.write_text("junction_aa\nCASSF\n")
    ref = tmp_path / "ref.tsv"
    pl.DataFrame({
        "gene": ["TRB"] * 2, "species": ["human"] * 2, "cdr3": ["CASSF"] * 2,
        "v": ["TRBV1"] * 2, "j": ["TRBJ1"] * 2, "epitope": ["AAA"] * 2,
        "mhc_a": ["A*01", "A*02"], "reference_id": ["one", "two"],
    }).write_csv(ref, separator="\t")
    with pytest.raises(SystemExit) as exc:
        main(["first-hit", str(query), "--vdjdb", str(ref),
              "--output-prefix", str(tmp_path / "out")])
    assert exc.value.code == 2
    assert 'reference selection has no valid junctions' in capsys.readouterr().err
