"""Recorded mock evidence remains unchanged by publication rendering."""
import pytest
import polars as pl


def test_report_preserves_recorded_p_q_and_all_mocks(tmp_path):
    pytest.importorskip('matplotlib')
    import matplotlib
    matplotlib.use('Agg')
    from vdjmatch.cli.repertoire_report import render
    counts=pl.DataFrame({'sample_id':['S']*201,'group_id':['T']*201,'replicate':range(-1,200),
                         'matched_curve_mean':[10.]+[1.]*200})
    summary=pl.DataFrame({'sample_id':['S'],'group_id':['T'],'original_p_curve_mean':[1/201],
                          'original_q_curve_mean':[.03]})
    result=render(counts,summary,'curve_mean',tmp_path/'report').row(0,named=True)
    assert result['recorded_p']==1/201 and result['recorded_q']==.03
    assert result['mock_panels']==200 and result['real_mock_ratio']==10
    assert (tmp_path/'report.pdf').exists()
    from matplotlib.image import imread
    height,width=imread(tmp_path/'report.page-1.png').shape[:2]
    assert width<1.5*height  # One target must not reserve three empty columns.
    with pytest.raises(ValueError,match='200 distinct mocks'):
        render(counts.head(200),summary,'curve_mean',tmp_path/'invalid')


def test_report_preserves_numeric_looking_sample_ids(tmp_path):
    from types import SimpleNamespace
    from vdjmatch.cli.repertoire_report import main

    pytest.importorskip("matplotlib")
    args = SimpleNamespace(counts=tmp_path/"counts.tsv", summary=tmp_path/"summary.tsv",
                           output_prefix=tmp_path/"result", metric="curve_mean")
    pl.DataFrame({"sample_id": ["01"] * 201 + ["1"] * 201, "group_id": ["03"] * 402,
                  "replicate": list(range(-1, 200)) * 2, "matched_curve_mean": [1.] * 402}
                 ).write_csv(args.counts, separator="\t")
    pl.DataFrame({"sample_id": ["01", "1"], "group_id": ["03", "03"],
                  "original_p_curve_mean": [1., 1.], "original_q_curve_mean": [1., 1.]}
                 ).write_csv(args.summary, separator="\t")
    assert main(args) == 0
    evidence = pl.read_csv(tmp_path/"result.evidence.tsv", separator="\t", infer_schema=False)
    assert evidence.select("sample_id", "group_id").rows() == [("01", "03"), ("1", "03")]
