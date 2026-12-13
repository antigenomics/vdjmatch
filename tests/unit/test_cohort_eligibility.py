"""The cohort verb's two rules: eligibility counts source records, the cap is ordered."""
from types import SimpleNamespace

import polars as pl

from vdjmatch.cli import cohort


def _run(tmp_path, monkeypatch, rows, *, min_records, cap,
         reference_population="curated-benchmark", mhc_class=None, all_valid=None,
         layout="flat"):
    frame = pl.DataFrame(rows)
    out = tmp_path / "cohort.tsv"
    args = SimpleNamespace(vdjdb=tmp_path / "unused.zip", species="human", locus="TRB",
                           reference_population=reference_population, min_records=min_records,
                           cap=cap, mhc_class=mhc_class, layout=layout, output=out)

    import vdjmatch.db as db
    from vdjmatch import reference
    from vdjmatch.runner import scoring
    if all_valid is not None:
        monkeypatch.setattr(reference, "mark_valid_junctions", all_valid)
    monkeypatch.setattr(db, "load", lambda *a, **k: frame)
    def reference_keys(raw, model, locus, *, species):
        assert species == args.species
        return raw, None

    monkeypatch.setattr(scoring, "_reference_keys", reference_keys)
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


def test_the_mhc_class_filter_restricts_the_cohort(tmp_path, monkeypatch):
    """Class is a stratum with its own contact geometry, so a run can ask for one."""
    rows = _rows({"AAAAAAAAA": 30}) + [
        dict(r, mhc_class="MHCII", mhc_a="HLA-DRA*01:01", mhc_b="HLA-DRB1*01:01")
        for r in _rows({"BBBBBBBBB": 30})]
    both = _run(tmp_path, monkeypatch, rows, min_records=30, cap=0)
    assert set(both["epitope"]) == {"AAAAAAAAA", "BBBBBBBBB"}
    only_one = _run(tmp_path, monkeypatch, rows, min_records=30, cap=0, mhc_class="MHCII")
    assert set(only_one["epitope"]) == {"BBBBBBBBB"}
    assert only_one.height == 30


def test_all_valid_is_an_explicit_historical_reproduction(tmp_path, monkeypatch):
    """Ordinary annotation reads the curated records. Reading every valid record instead
    is a reproduction of an older population and has to be asked for by name, so the
    widening goes through its own function rather than a default."""
    widened = []

    def _all_valid(raw):
        widened.append(raw.height)
        return raw

    rows = _rows({"AAAAAAAAA": 30})
    _run(tmp_path, monkeypatch, rows, min_records=30, cap=0)
    assert widened == [], "the curated default must not widen the population"
    _run(tmp_path, monkeypatch, rows, min_records=30, cap=0,
         reference_population="all-valid", all_valid=_all_valid)
    assert widened == [30]


def test_the_airr_layout_is_the_same_cohort_in_the_spelling_the_verbs_read(tmp_path, monkeypatch):
    """One row per chain, keyed by pair_id, with the label in ``epitope``.

    The flat layout joins against a clustering label table; this one is handed straight to
    ``score`` as both the query table and, under ``--reference-format labels``, the
    reference, which is what makes a cohort searchable against itself.
    """
    rows = _rows({"AAAAAAAAA": 31})
    flat = _run(tmp_path, monkeypatch, rows, min_records=30, cap=0)
    airr = _run(tmp_path, monkeypatch, rows, min_records=30, cap=0, layout="airr")
    assert airr.height == flat.height
    assert set(airr.columns) == {"pair_id", "query_id", "locus", "species", "junction_aa",
                                 "v_call", "epitope", "mhc_a", "mhc_b", "mhc_class"}
    assert airr["query_id"].n_unique() == airr.height
    assert airr["locus"].unique().to_list() == ["TRB"]
    assert sorted(airr["junction_aa"]) == sorted(flat["junction_aa_beta"])
