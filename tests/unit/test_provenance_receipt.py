"""The receipt written beside an output table: which build, against which catalogue."""
import json
from pathlib import Path

import pytest

from vdjmatch import provenance


def test_the_stack_names_every_dependency_a_result_depends_on():
    recorded = provenance.stack()
    assert recorded["vdjmatch"]
    for name in ("seqtree", "vdjtools", "polars", "scipy"):
        # Absent is recorded, never omitted: a missing key cannot be told from a receipt
        # written before that key existed.
        assert name in recorded and recorded[name]


def test_stamp_records_the_command_and_round_trips(tmp_path):
    table = tmp_path / "scores.tsv"
    table.write_text("a\tb\n1\t2\n")
    record = provenance.stamp(table, command=["vdjmatch", "annotate", "q.tsv"],
                              columns=["a", "b"])
    assert record["command"] == ["vdjmatch", "annotate", "q.tsv"]
    assert record["columns"] == ["a", "b"]
    assert provenance.read(table) == record
    assert json.loads((tmp_path / "scores.tsv.provenance.json").read_text()) == record


def test_stamp_defaults_to_this_process_argv(tmp_path):
    record = provenance.stamp(tmp_path / "out")
    assert isinstance(record["command"], list) and record["command"]


def test_a_reference_is_recorded_by_its_digest_not_only_its_tag(tmp_path):
    archive = tmp_path / "reference.zip"
    archive.write_bytes(b"not really a zip, but it has bytes")
    record = provenance.stamp(tmp_path / "out", reference=archive)
    from vdjmatch.db.cache import sha256

    assert record["reference"]["sha256"] == sha256(archive)
    assert record["reference"]["tag"]


def test_a_cached_release_supplies_the_tag_that_was_actually_read(tmp_path):
    folder = tmp_path / "github" / "abc"
    folder.mkdir(parents=True)
    archive = folder / "release.zip"
    archive.write_bytes(b"bytes")
    (folder / "release.json").write_text(json.dumps({"tag": "2026-06-03", "bundle": "legacy"}))
    record = provenance.stamp(tmp_path / "out", reference=archive)
    assert record["reference"]["tag"] == "2026-06-03", "the file on disk wins over the default"


def test_check_is_empty_when_the_stack_is_unchanged(tmp_path):
    provenance.stamp(tmp_path / "out")
    assert provenance.check(tmp_path / "out") == {}


def test_check_reports_each_difference_without_raising(tmp_path):
    target = Path(str(tmp_path / "out") + ".provenance.json")
    target.write_text(json.dumps({"software": {"vdjmatch": "0.0.1", "seqtree": "0.0.1"}}))
    differences = provenance.check(tmp_path / "out")
    assert set(differences) == {"vdjmatch", "seqtree"}
    recorded, installed = differences["vdjmatch"]
    assert recorded == "0.0.1" and installed == provenance.stack()["vdjmatch"]


def test_a_missing_receipt_is_an_error_not_a_silent_empty_answer(tmp_path):
    with pytest.raises(FileNotFoundError):
        provenance.read(tmp_path / "never-written")
