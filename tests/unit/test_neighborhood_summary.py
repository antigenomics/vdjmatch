"""Coverage is a union within a sample, including the zero-hit population."""
import polars as pl
import pytest

from vdjmatch import summarize_neighborhoods
from vdjmatch.cli.__main__ import main


def test_overlapping_queries_and_sample_denominators(tmp_path):
    q = pl.DataFrame({"id": ["01", "1", "3"], "panel": ["a", "a", "b"]})
    r = pl.DataFrame({"id": ["01", "1", "3"], "sample_id": ["01", "01", "1"], "reads": [5, 3, 0]})
    edges = pl.DataFrame({"query": ["01", "01", "1", "3"], "reference": ["01", "01", "01", None],
                          "distance": [0., 0., 1., None]})
    result = summarize_neighborhoods(edges, q, r, id_col="id", reference_id_col="id",
                                     group_col="panel", count_col="reads")
    assert result.rows() == [
        ("a", "01", 2, 2, 8, 2, 0., 1, 5, 5/8), ("a", "1", 2, 1, 0, 0, None, 0, 0, None),
        ("b", "01", 1, 2, 8, 0, None, 0, 0, 0.), ("b", "1", 1, 1, 0, 0, None, 0, 0, None)]
    args = ["summarize", "--group-col", "panel", "--id-col", "id", "--reference-id-col", "id",
            "--count-col", "reads", "--output", str(tmp_path / "out.tsv")]
    for name, frame in [("queries", q), ("reference", r), ("edges", edges)]:
        path = tmp_path / (name + ".tsv")
        frame.write_csv(path, separator="\t")
        args.extend(["--" + name, str(path)])
    assert main(args) == 0
    assert (tmp_path / "out.tsv").read_text() == result.write_csv(separator="\t")
    with pytest.raises(FileExistsError):
        main(args)


def test_empty_edges_and_default_row_indices():
    frame = pl.DataFrame({"junction_aa": ["CASSF", "CATTF"]})
    edges = pl.DataFrame({"query": [0], "reference": [1], "distance": [1.]})
    for e, matches in [(edges, 1), (edges.clear(), 0)]:
        row = summarize_neighborhoods(e, frame, frame, sample_col=None).row(0, named=True)
        assert row["n_queries"] == row["total_count"] == 2
        assert row["matched_fraction"] == matches / 2


@pytest.mark.parametrize("column,value", [("query","q"), ("reference","r"), ("distance","bad"),
                                           ("distance","-1"), ("distance","inf"), ("distance",None)])
def test_bad_edges_refused(column, value):
    frame = pl.DataFrame({"sample_id": ["01"]})
    edges = pl.DataFrame({"query": ["0"], "reference": ["0"], "distance": ["0"]}).with_columns(
        pl.lit(value).alias(column))
    with pytest.raises(ValueError):
        summarize_neighborhoods(edges, frame, frame)


def test_ambiguous_reference_keys_and_invalid_weights_refused():
    frame = pl.DataFrame({"sample_id": ["01", "1"], "id": ["x", "x"], "n": ["1.5", "2"]})
    edges = pl.DataFrame({"query": [0], "reference": [0], "distance": [0.]})
    with pytest.raises(ValueError, match="unique"):
        summarize_neighborhoods(edges, frame, frame, reference_id_col="id")
    with pytest.raises(ValueError, match="integer"):
        summarize_neighborhoods(edges, frame, frame, count_col="n")
