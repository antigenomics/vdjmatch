"""What `vdjmatch blast` refuses, and the two tabular forms it writes. 2026-12-04.

The open-set gate reads its false-call rate off this verb, so the contract that matters is
not only the arithmetic: it is that a query run and a null run which disagree about the
scorer, the reference, the exact-hit policy or the tie rule cannot be calibrated against
each other at all. A cutoff fitted on a background scored by a different rule is a number
about nothing, and it would look exactly like a number about something.

The score directories here are built by hand rather than by running the scorer: the
validation under test is of the manifest contract, and a real run would pin the catalogue
rather than the contract.
"""
import json

import polars as pl
import pytest

from vdjmatch.cli.__main__ import main
from vdjmatch.db.cache import sha256

BINDING = dict(
    score_geometry={"matrix": "vdjam"}, species="human", exact_hits_excluded=False, reference_keys=4,
    region_weights={"cdr1": 1.0}, competitive_rule="inverse-rank",
    software={"vdjmatch": "1.4.0"}, v_loop_model_sha256="a" * 64,
    source_sha256="b" * 64, locus="TRB", reference_population="curated-benchmark",
    tie_policy="abstain", literal_tie_min_score=None,
)


def _score_dir(path, *, scores, null_source=None, **override):
    """A score run as `blast` reads one: maxima, targets and a signed manifest."""
    path.mkdir(parents=True, exist_ok=True)
    rows = {
        "query_id": [f"q{i}" for i in range(len(scores))],
        "target": [None if s is None else "EPITOPE" for s in scores],
        "maximum": scores, "score": scores,
        "tied": [False] * len(scores),
    }
    if null_source is not None:
        rows["outcome"] = ["null"] * len(scores)
        rows["null_source"] = [null_source] * len(scores)
    pl.DataFrame(rows).write_csv(path / "maxima.tsv", separator="\t")
    pl.DataFrame({"epitope": ["EPITOPE"], "mhc_a": ["HLA-A*02:01"],
                  "mhc_b": ["B2M"], "mhc_class": ["MHCI"]}).write_csv(
        path / "targets.tsv", separator="\t")
    # The query digest identifies the input table, which is what tells an in-sample
    # calibration from a cross-population one; two different runs must not share it.
    manifest = dict(BINDING, queries=len(scores),
                    inputs_sha256={"reference": "c" * 64,
                                   "queries": sha256(path / "maxima.tsv")},
                    outputs_sha256={"maxima.tsv": sha256(path / "maxima.tsv"),
                                    "targets.tsv": sha256(path / "targets.tsv")})
    if null_source is not None:
        manifest["null_source"] = null_source
    manifest.update(override)
    (path / "manifest.json").write_text(json.dumps(manifest))
    return path


def _blast(tmp_path, queries, nulls, *extra, name="out"):
    prefix = tmp_path / name
    assert main(["blast", str(queries), "--null-dir", str(nulls), "--target-fpr", "0.1",
                 "--confidence", "0.9", "--output-prefix", str(prefix), *extra]) == 0
    return prefix


def _pair(tmp_path, **override):
    nulls = _score_dir(tmp_path / "null", scores=[float(i) for i in range(20)],
                       null_source="generated")
    queries = _score_dir(tmp_path / "q", scores=[0.5, 19.5, 100.0], **override)
    return queries, nulls


def _refused(capsys, pattern, call):
    import re
    with pytest.raises(SystemExit):
        call()
    message = capsys.readouterr().err
    assert re.search(pattern, message), message


def test_the_call_table_carries_both_terms_of_the_tail_not_a_bare_number(tmp_path):
    queries, nulls = _pair(tmp_path)
    prefix = _blast(tmp_path, queries, nulls)
    calls = pl.read_csv(f"{prefix}.calls.tsv", separator="\t")
    assert {"null_queries", "null_tail_count", "evalue"} <= set(calls.columns)
    # E is the inclusive tail count over the null size, with no asymptotic form between.
    assert (calls["evalue"] == calls["null_tail_count"] / calls["null_queries"]).all()
    assert (calls["null_queries"] == 20).all()
    # A query above every null has one null at least as good as itself only if ties are
    # counted inclusively; 100.0 beats all twenty, so its tail is empty.
    best = calls.filter(pl.col("query_id") == "q2")
    assert best["null_tail_count"][0] == 0 and best["evalue"][0] == 0.0


def test_the_manifest_says_whether_the_cutoff_was_fitted_on_these_same_queries(tmp_path):
    """In-sample, the realized rate is the fit's own target by construction, so a reader
    has to be able to tell the two apart without rerunning anything."""
    queries, nulls = _pair(tmp_path)
    _blast(tmp_path, queries, nulls, name="separate")
    _blast(tmp_path, nulls, nulls, name="replayed")
    read = lambda name: json.loads((tmp_path / f"{name}.manifest.json").read_text())
    assert read("separate")["calibration_bank_replayed"] is False
    assert read("replayed")["calibration_bank_replayed"] is True


def test_outfmt_six_is_headerless_and_seven_records_the_run(tmp_path):
    queries, nulls = _pair(tmp_path)
    six = _blast(tmp_path, queries, nulls, "--outfmt", "6", name="six")
    body = (tmp_path / "six.calls.tsv").read_text()
    assert not body.startswith("qseqid") and body.count("\n") == 3
    assert len(body.splitlines()[0].split("\t")) == 4

    seven = _blast(tmp_path, queries, nulls, "--outfmt", "7", name="seven")
    text = (tmp_path / "seven.calls.tsv").read_text()
    assert text.startswith("# vdjmatch blast")
    assert "# Fields: qseqid, sseqid, score, evalue" in text
    assert text.rstrip().endswith("# BLAST processed 3 queries")
    # The same rows, with the run recorded around them.
    assert [l for l in text.splitlines() if not l.startswith("#")] == body.splitlines()


def test_a_null_run_that_never_declared_its_source_cannot_calibrate(tmp_path, capsys):
    undeclared = _score_dir(tmp_path / "plain", scores=[1.0, 2.0, 3.0])
    queries = _score_dir(tmp_path / "q", scores=[1.0])
    _refused(capsys, "null population must match",
             lambda: _blast(tmp_path, queries, undeclared))


def test_a_query_and_null_scored_by_different_rules_cannot_calibrate(tmp_path, capsys):
    # One substitution table ships, so the geometry case differs in its region set: the
    # contract is that any difference in the scoring rule refuses calibration.
    for differs in ({"score_geometry": {"matrix": "vdjam", "v_regions": "cdr12"}}, {"locus": "TRA"}, {"exact_hits_excluded": True},
                    {"competitive_rule": "hard"}, {"reference_population": "all-valid"},
                    {"inputs_sha256": {"reference": "e" * 64, "queries": "d" * 64}}):  # noqa: E501
        queries, nulls = _pair(tmp_path / str(sorted(differs)[0]), **differs)
        _refused(capsys, "must match in locus, reference, model, scorer",
                 lambda q=queries, n=nulls: _blast(tmp_path, q, n,
                                                   name=f"x{sorted(differs)[0]}"))


def test_a_manifest_missing_its_exact_hit_policy_is_refused(tmp_path, capsys):
    queries, nulls = _pair(tmp_path, exact_hits_excluded="no")
    _refused(capsys, "must declare its exact-hit policy",
             lambda: _blast(tmp_path, queries, nulls))


def test_a_maxima_table_that_lost_rows_since_its_manifest_is_refused(tmp_path, capsys):
    queries, nulls = _pair(tmp_path)
    frame = pl.read_csv(queries / "maxima.tsv", separator="\t", infer_schema_length=0)
    frame.head(2).write_csv(queries / "maxima.tsv", separator="\t")
    _refused(capsys, "differs from its score manifest",
             lambda: _blast(tmp_path, queries, nulls))


def test_a_withheld_peptide_run_is_not_an_ordinary_population(tmp_path, capsys):
    queries, nulls = _pair(tmp_path, withholding_folds=[[0]])
    _refused(capsys, "ordinary score populations",
             lambda: _blast(tmp_path, queries, nulls))


def test_an_unsupported_query_keeps_its_row_and_is_never_accepted(tmp_path):
    nulls = _score_dir(tmp_path / "null", scores=[float(i) for i in range(20)],
                       null_source="generated")
    queries = _score_dir(tmp_path / "q", scores=[100.0, None, 0.0])
    prefix = _blast(tmp_path, queries, nulls)
    calls = pl.read_csv(f"{prefix}.calls.tsv", separator="\t", infer_schema_length=None)
    assert calls.height == 3, "an abstention is a decision, not a row to drop"
    unsupported = calls.filter(pl.col("query_id") == "q1")
    assert unsupported["call_status"][0] != "accepted"
    assert json.loads((tmp_path / "out.manifest.json").read_text())["queries"] == 3
