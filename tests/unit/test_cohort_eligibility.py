"""The cohort verb's two rules: eligibility counts source records, the cap is ordered."""
from types import SimpleNamespace

import polars as pl

from vdjmatch.cli import cohort


def _run(tmp_path, monkeypatch, rows, *, min_records, cap):
    frame = pl.DataFrame(rows)
    out = tmp_path / "cohort.tsv"
    args = SimpleNamespace(vdjdb=tmp_path / "unused.zip", species="human", locus="TRB",
                           reference_population="curated-benchmark", min_records=min_records,
                           cap=cap, mhc_class=None, output=out)

    import vdjmatch.db as db
    from vdjmatch.cli import score
    monkeypatch.setattr(db, "load", lambda *a, **k: frame)
    monkeypatch.setattr(score, "_reference_keys", lambda raw, model, locus: (raw, None))
    monkeypatch.setattr("vdjmatch.match.geometry.load_v_loops", lambda species: None)
    cohort.run(args)
    return pl.read_csv(out, separator="\t", infer_schema_length=None)


def _rows(counts):
    """`counts` maps a peptide to how many source records it carries, all distinct."""
    rows = []
    for epitope, n in counts.items():
        for i in range(n):
            rows.append({"epitope": epitope, "mhc_a": "HLA-A*02:01", "mhc_b": "B2M",
                         "mhc_class": "MHCI", "cdr3b": f"CASS{epitope[:2]}{i:04d}F",
                         "nativeb": "TRBV7-9*01"})
    return rows


def test_a_peptide_below_the_record_floor_is_dropped(tmp_path, monkeypatch):
    table = _run(tmp_path, monkeypatch, _rows({"AAAAAAAAA": 30, "BBBBBBBBB": 29}),
                 min_records=30, cap=0)
    assert set(table["epitope"]) == {"AAAAAAAAA"}
    assert table.height == 30


def test_a_repeated_clone_does_not_qualify_a_peptide(tmp_path, monkeypatch):
    # Thirty rows, one receptor: thirty observations of a clone, not of the peptide. The
    # group qualifies on source records and then collapses to the one distinct receptor.
    rows = [{"epitope": "CCCCCCCCC", "mhc_a": "HLA-A*02:01", "mhc_b": "B2M",
             "mhc_class": "MHCI", "cdr3b": "CASSQQQQQF", "nativeb": "TRBV7-9*01"}] * 30
    table = _run(tmp_path, monkeypatch, rows, min_records=30, cap=0)
    assert table.height == 1


def test_the_balanced_cap_is_off_by_default(tmp_path, monkeypatch):
    # The ordinary cohort is a floor only. Capping from above discards evidence a query
    # would otherwise match, so nothing does it unless --balanced-cap asks by name.
    table = _run(tmp_path, monkeypatch, _rows({"AAAAAAAAA": 50}), min_records=30, cap=0)
    assert table.height == 50


def test_the_cap_takes_the_stable_key_order_not_a_sample(tmp_path, monkeypatch):
    first = _run(tmp_path, monkeypatch, _rows({"AAAAAAAAA": 50}), min_records=30, cap=10)
    shuffled = _rows({"AAAAAAAAA": 50})[::-1]
    second = _run(tmp_path, monkeypatch, shuffled, min_records=30, cap=10)
    assert first.height == 10
    assert first["junction_aa_beta"].to_list() == second["junction_aa_beta"].to_list()


def test_the_cap_applies_per_peptide(tmp_path, monkeypatch):
    table = _run(tmp_path, monkeypatch, _rows({"AAAAAAAAA": 50, "BBBBBBBBB": 40}),
                 min_records=30, cap=10)
    assert table.group_by("epitope").len()["len"].to_list() == [10, 10]
