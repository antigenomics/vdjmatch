"""Small synthetic repertoires exercise the row and tie contracts of dist."""

import polars as pl
import pytest
from polars.testing import assert_frame_equal

from vdjmatch import distances, summarize_neighborhoods
from vdjmatch.io import airr
from vdjmatch.cli.__main__ import main
from vdjmatch.distances import receptor_distances


@pytest.fixture
def receptors():
    return pl.DataFrame({
        "id": ["01", "2", "1", "3"],
        "junction_aa": ["CASSLGQAYEQYF", "CASRPTSGLYNSPLHF", "CASSLGQAYEQYF", "CASSLGQAYEQYF"],
        "v_call": ["TRBV7-9"] * 4,
    })


def test_tied_zeros_and_unmatched_in_input_order(receptors):
    hits = receptor_distances(receptors, id_col="id", nearest=1, radius=0,
                              keep_unmatched=True, exclude_self=True)
    assert hits.rows() == [
        ("01", "1", 0.0), ("01", "3", 0.0), ("2", None, None),
        ("1", "01", 0.0), ("1", "3", 0.0), ("3", "01", 0.0), ("3", "1", 0.0),
    ]


def test_rectangular_nonzero_ties_and_typed_empty(receptors, tmp_path):
    ref = tmp_path / "ref.tsv"
    receptors[[0, 2, 3]].write_csv(ref, separator="\t")
    query = receptors[[1]]
    hits = receptor_distances(query, ref, nearest=2, reference_id_col="id")
    assert hits["reference"].to_list() == ["01", "1", "3"]
    assert hits["query"].to_list() == [0] * 3
    assert hits["distance"].n_unique() == 1 and hits["distance"][0] > 0
    empty = receptor_distances(query, ref, radius=0, reference_id_col="id")
    assert_frame_equal(empty, hits.head(0))
    assert_frame_equal(receptor_distances(query.head(0), ref, reference_id_col="id"), empty)
    assert receptor_distances(query, receptors.head(0), keep_unmatched=True).rows() == [(0, None, None)]


def test_streamed_cli_matches_one_plane(receptors, tmp_path, monkeypatch):
    queries = tmp_path / "receptors.tsv"
    out = tmp_path / "edges.tsv"
    receptors.write_csv(queries, separator="\t")
    expected = receptor_distances(queries, id_col="id", nearest=1, radius=0,
                                  keep_unmatched=True, exclude_self=True)
    original = distances._distance_blocks

    def small_blocks(*args, **kwargs):
        # The scorer sizes blocks by its declared column count.
        kwargs["columns"] = 4_000_000
        yield from original(*args, **kwargs)

    monkeypatch.setattr(distances, "_distance_blocks", small_blocks)
    assert main(["dist", str(queries), "--id-col", "id", "--exclude-self", "--keep-unmatched",
                 "--nearest", "1", "--radius", "0", "--output", str(out)]) == 0
    assert out.read_bytes() == expected.write_csv(separator="\t").encode()


def test_paired_uses_both_chains(receptors):
    paired = receptors[[0, 2]].with_columns(
        junction_aa_alpha=pl.Series(["CAVRDSNYQLIW", "CAVRDSRYQLIW"]), v_call_alpha=pl.lit("TRAV12-2"))
    hits = receptor_distances(paired, locus="paired", exclude_self=True)
    assert hits["distance"][0] == hits["distance"][1] > 0


@pytest.mark.parametrize("kwargs, message", [
    ({"nearest": 0}, "nearest"), ({"nearest": True}, "nearest"), ({"nearest": 2.5}, "nearest"),
    ({"radius": float("nan")}, "radius"), ({"radius": -1}, "radius"),
    ({"reference_id_col": "absent"}, "absent"), ({"id_col": "v_call"}, "unique"),
    ({"threads": -1}, "threads"), ({"exclude_self": True}, "exclude_self"),
    ({"species": "invalid"}, "species"), ({"locus": "invalid"}, "locus"),
])
def test_invalid_options(receptors, kwargs, message):
    with pytest.raises(ValueError, match=message):
        receptor_distances(receptors, receptors, **kwargs)


def test_failed_stream_leaves_no_partial_file(receptors, tmp_path, monkeypatch):
    source, out = tmp_path / "queries.tsv", tmp_path / "out.tsv"
    receptors.write_csv(source, separator="\t")

    def fail(*args, **kwargs):
        yield pl.DataFrame({"query": [0], "reference": [0], "distance": [0.0]})
        raise ValueError("second block failed")

    monkeypatch.setattr(distances, "_pair_blocks", fail)
    with pytest.raises(SystemExit):
        main(["dist", str(source), "--output", str(out)])
    assert not out.exists()


def test_explicit_self_search_reuses_input_and_preserves_axis_ids(receptors, tmp_path, monkeypatch):
    source = tmp_path / "cohort.tsv"
    receptors.write_csv(source, separator="\t")
    expected = receptor_distances(receptors, receptors.clone(), id_col="id", radius=48)
    assert expected["reference"].dtype.is_integer()
    assert expected.filter(pl.col("distance") == 0).height == 10  # four self hits and six duplicates

    from unittest.mock import Mock
    read = Mock(wraps=airr.read_table)
    normalize = Mock(wraps=distances._receptors)
    monkeypatch.setattr(airr, "read_table", read)
    monkeypatch.setattr(distances, "_receptors", normalize)
    out = tmp_path / "edges.tsv"
    assert main(["dist", str(source), "--reference", str(source), "--id-col", "id",
                 "--radius", "48", "--output", str(out)]) == 0
    assert out.read_bytes() == expected.write_csv(separator="\t").encode()
    assert read.call_count == normalize.call_count == 1
    summary = summarize_neighborhoods(expected, source, source, id_col="id", sample_col=None)
    assert summary["n_matched"].item() == receptors.height
    assert read.call_count == 2  # one read per analysis, including the summary
