"""Synthetic cohort collection and identity restoration; no scientific computation."""
import json
import os
import types
from pathlib import Path
import subprocess
import sys

import polars as pl
import pytest

from vdjmatch.runner.annotation import annotate_repertoires


def test_public_api_starts_without_thread_environment(tmp_path):
    root = Path(__file__).resolve().parents[2]
    code = """
import sys
from vdjmatch import annotate_repertoires
assert 'polars' not in sys.modules
result = annotate_repertoires(sys.argv[1], reference=sys.argv[2], output_prefix=sys.argv[3])
assert result['queries'].height == 2
assert result['manifest']['reference_population'] == 'curated-benchmark'
assert result['manifest']['score_models'] == ['vdjmatch']
assert 'call_status' not in result['selection'].columns
from vdjmatch.runner import annotate_sample
assert callable(annotate_sample)
assert not any(name == 'vdjmatch.cli' or name.startswith('vdjmatch.cli.') for name in sys.modules)
"""
    env = {k: v for k, v in os.environ.items() if k not in {
        'POLARS_MAX_THREADS', 'OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS',
        'MKL_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS'}}
    result = subprocess.run([sys.executable, '-c', code,
        str(root / 'examples/inputs/cohort/sample_a.tsv'),
        str(root / 'examples/inputs/reference.tsv'), str(tmp_path / 'fresh')],
        env=env, capture_output=True, text=True, timeout=30)
    assert result.returncode == 0, result.stderr


def test_named_score_geometry_uses_vdjmatch(tmp_path):
    examples = Path(__file__).resolve().parents[2] / "examples" / "inputs"
    out = annotate_repertoires(examples / "cohort/sample_a.tsv", reference=examples / "reference.tsv",
                               output_prefix=tmp_path / "scored", threads=1,
                               score_matrix="vdjam", score_regions="cdr12-fmu")
    assert out["manifest"]["score_models"] == ["vdjmatch"]
    assert out["selection"]["selected_epitope"].to_list() == ["DEMO_A", "DEMO_A"]


#: annotate validates the reference before it reaches the scorer, which the intercepted
#: core never reads; any loadable release stands in for it.
REFERENCE = Path(__file__).resolve().parents[2] / "examples" / "inputs" / "reference.tsv"


def table(path, *, locus="TRB", paired=False):
    frame = (pl.DataFrame({"clone_id": ["007", "007"], "clonotype_id": ["type-a", "type-b"],
        "query_id": ["001", "002"], "sequence_id": ["seq-a", "seq-b"], "locus": ["TRA", "TRB"],
        "v": ["TRAV1", "TRBV1"], "j": ["TRAJ1", "TRBJ1"], "junction_aa": ["CAVF", "CASSF"]}) if paired else
        pl.DataFrame({"query_id": ["001"], "sequence_id": ["seq-a"], "clonotype_id": ["type-a"],
            "locus": [locus], "v": ["TRAV1" if locus == "TRA" else "TRBV1"], "junction_aa": ["CAVF"]}))
    frame.write_csv(path, separator="\t")
    return path


@pytest.fixture
def core(monkeypatch):
    """Intercept the VDJmatch score at the one place annotate calls it per population.

    This replaced an interception of the neighbour CLI, which was the kernel annotation
    route's core; annotate now has a single core and these tests check the input
    plumbing around it, not the scoring.
    """
    from vdjmatch.runner import annotation
    calls = []
    def run(sample, part, reference, context, threads, reference_population, exclude_exact, locus,
            tie_policy, distance_options):
        assert context['species'] in ('human', 'mouse')
        # The deployed rule reaches the core: the position weighting and the division that
        # puts the distance in the deployed unit travel with the table, not beside it.
        assert distance_options['position_weighting'] == 'auto'
        assert distance_options['cost_table_scale'] == context['distance_units'][0] / 4
        # Only the paired population is written to disk; the core is handed the frame.
        raw = part
        calls.append((types.SimpleNamespace(sample=str(sample), locus=locus, threads=threads,
            reference_population=reference_population, exclude_exact=exclude_exact,
            tie_policy=tie_policy, species=context['species']), raw))
        if locus == "paired":
            ids = raw.select("clone_id").unique(maintain_order=True).with_row_index("query_id")["query_id"]
        else:
            ids = raw["query_id"]
        query = pl.DataFrame({"query_id": ids, "status": ["matched"] * len(ids)})
        disposition = pl.DataFrame({"query_id": ids, "selection_status": ["ranked_evidence"] * len(ids),
            "score_model": ["vdjmatch"] * len(ids)})
        axis = pl.DataFrame({"target": pl.Series([], dtype=pl.String)})
        from vdjmatch.runner.scoring import _score_binding
        binding = _score_binding(0, exclude_exact, context=context, species=context['species'],
            locus=locus, reference_population=reference_population, tie_policy=tie_policy,
            distance_options=distance_options)
        return query, disposition, binding, axis
    monkeypatch.setattr(annotation, "_score_population", run)
    return calls


def test_directory_batches_once_per_population_and_restores_ids(tmp_path, core):
    inputs = tmp_path / "inputs"; inputs.mkdir()
    table(inputs / "b.tsv"); table(inputs / "a.tsv", locus="TRA")
    out = annotate_repertoires(inputs, reference=REFERENCE, output_prefix=tmp_path / "out", threads=2)
    assert [a.locus for a, _ in core] == ["TRA", "TRB"]
    assert len({i for _, raw in core for i in raw["query_id"]}) == 2
    assert out["queries"]["sample_id"].to_list() == ["a", "b"]
    assert out["queries"]["source_query_id"].to_list() == ["001", "001"]
    assert out["queries"]["source_sequence_id"].to_list() == ["seq-a", "seq-a"]
    assert out["queries"]["clonotype_id"].to_list() == ["type-a", "type-a"]
    assert all(a.threads == 2 for a, _ in core)
    assert all(a.reference_population == 'curated-benchmark' for a, _ in core)
    assert Path(str(tmp_path / "out") + ".queries.tsv").exists()
    assert Path(str(tmp_path / "out") + ".selection.tsv").exists()
    assert out["manifest"]["native_threads"] == 2
    assert all(not Path(a.sample).exists() for a, _ in core)


def test_all_valid_baseline_remains_explicit(tmp_path, core):
    source = table(tmp_path / 'input.tsv')
    annotate_repertoires(source, reference=REFERENCE, output_prefix=tmp_path / 'baseline',
                         reference_population='all-valid')
    assert core[0][0].reference_population == 'all-valid'
    assert not core[0][0].exclude_exact


def test_pairs_are_scoped_to_samples_and_keep_both_ids(tmp_path, core):
    a = table(tmp_path / "one.tsv", paired=True); b = table(tmp_path / "two.tsv", paired=True)
    out = annotate_repertoires([a, b], reference=REFERENCE, output_prefix=tmp_path / "out")
    # The VDJmatch score scores each chain's marginal beside the paired population, so a
    # genuinely paired cohort reaches the core three times, not once.
    assert [a.locus for a, _ in core] == ["TRA", "TRB", "paired"]
    paired_call = next(raw for a, raw in core if a.locus == "paired")
    assert paired_call["clone_id"].n_unique() == 2
    q = out["queries"]
    assert q["clone_id"].to_list() == ["007", "007"]
    assert q["source_query_ida"].to_list() == ["001", "001"]
    assert q["source_query_idb"].to_list() == ["002", "002"]
    assert q["clonotype_ida"].to_list() == ["type-a", "type-a"]
    assert q["clonotype_idb"].to_list() == ["type-b", "type-b"]


def test_ordinary_paired_mouse_annotation_defaults_to_the_vdjmatch_score(tmp_path):
    from types import SimpleNamespace
    from zipfile import ZipFile

    from vdjmatch.cli.score import main as replay_paired
    from vdjmatch.match.geometry import load_v_loops

    model = load_v_loops("mouse")
    alpha, beta = [next(v for v, entry in model.items() if entry["locus"] == lane)
                   for lane in ("TRA", "TRB")]
    reference = tmp_path / "reference.tsv"
    pl.DataFrame({
        "gene": ["TRA", "TRB"], "cdr3": ["CASAAAAAFF", "CASSRRRRFF"],
        "v": [alpha, beta], "j": ["TRAJ1*01", "TRBJ1-1*01"], "epitope": ["PEPTIDE"] * 2,
        "mhc_a": ["H2-Kb"] * 2, "mhc_b": ["B2M"] * 2, "mhc_class": ["MHCI"] * 2,
        "species": ["MusMusculus"] * 2, "complex_id": [1, 1],
    }).write_csv(reference, separator="\t")
    pairs = tmp_path / "pairs.tsv"
    pl.DataFrame({"pair_id": ["007", "008"], "junction_aa_alpha": [" casaaaaaff ", "CASAAAAAFF"],
                  "junction_aa_beta": ["cassrrrrff", "CASSRRRRFF"], "v_alpha": [alpha] * 2, "v_beta": [beta] * 2,
                  "species": ["mouse", "human"]}
                 ).write_csv(pairs, separator="\t")
    out = annotate_repertoires(pairs, reference=reference, species="MusMusculus",
                               output_prefix=tmp_path / "paired")
    assert out["manifest"]["score_models"] == ["vdjmatch"]
    assert out["manifest"]["population_service_calls"] == 3
    assert out["manifest"]["marginal_chain_rows"] == {"TRA": 2, "TRB": 2}
    assert out["selection"].select("pair_id", "score", "selected_epitope").rows() == [
        ("007", 0., "PEPTIDE"), ("008", None, None)]
    assert out["queries"]["status"].to_list() == ["matched", "unselected_species"]
    unpaired = tmp_path / "unpaired.tsv"
    pl.read_csv(reference, separator="\t").head(1).write_csv(unpaired, separator="\t")
    out = annotate_repertoires(pairs, reference=unpaired, species="MusMusculus",
                               output_prefix=tmp_path / "empty-reference")
    assert out["queries"]["status"].to_list() == ["no_reference", "unselected_species"]
    assert out["selection"]["score"].null_count() == 2
    assert out["TRA.selection"].select("source_pair_id", "score", "selected_epitope").rows() == [
        ("007", 0., "PEPTIDE"), ("008", None, None)]
    assert "call_status" not in out["TRA.selection"].columns

    release = tmp_path / "release.zip"
    with ZipFile(release, "w") as archive:
        archive.write(reference, "vdjdb.txt")
    null_query = tmp_path / "null.tsv"
    pl.read_csv(pairs, separator="\t", schema_overrides={"pair_id": pl.String}).head(1).drop(
        "species").with_columns(pl.lit("CASAAAAAFF").alias("junction_aa_alpha"),
                                pl.lit("CASSRRRRFF").alias("junction_aa_beta"),
                                pl.col("pair_id").alias("query_id")).write_csv(null_query, separator="\t")
    null_dir = tmp_path / "null"
    assert replay_paired(SimpleNamespace(queries=null_query, vdjdb=release, null_source="generated",
                                        output_dir=null_dir, exclude_exact=False, withhold_peptides=None,
                                        threads=1)) == 0

    from vdjmatch.cli import competitive
    from vdjmatch.cli.blast import _source
    from vdjmatch.db.cache import sha256
    from vdjmatch.evalue import competitive as reducer

    ranking_dir = tmp_path / "raw-ranking"
    ranking_args = SimpleNamespace(queries=null_query, vdjdb=release, exclude_exact=False,
                                   output_dir=ranking_dir, threads=1)
    assert competitive.mouse_paired_main(ranking_args) == 0
    with pytest.raises(ValueError, match="fresh output directory"):
        competitive.mouse_paired_main(ranking_args)
    _, binding, *_ = _source(ranking_dir)
    _, null_binding, *_ = _source(null_dir)
    assert binding == null_binding
    for exclude_exact, expected in ((False, 0.), (True, None)):
        neighborhood_dir = tmp_path / f"neighborhood-{exclude_exact}"
        assert replay_paired(SimpleNamespace(
            queries=null_query, vdjdb=release, null_source=None, output_dir=neighborhood_dir,
            exclude_exact=exclude_exact, withhold_peptides=None, threads=1,
            neighborhood="early", maxima_only=True,
        )) == 0
        neighborhood, neighborhood_binding, *_ = _source(neighborhood_dir)
        assert neighborhood["score"].to_list() == [expected]
        assert neighborhood_binding["exact_hits_excluded"] is exclude_exact
        assert neighborhood_binding["competitive_rule"]["neighborhood"] == "early"
        # The receipt must name the reduction and radius route this search took:
        # the 1.3.2/1.3.3 fast paths are gated, and a run that falls back to the
        # dense route is otherwise indistinguishable from one that is merely slow.
        paths = json.loads((neighborhood_dir / "manifest.json").read_text())["reduction_paths"]
        assert [name for name in paths if name.startswith("reduce:")]
        assert [name for name in paths if name.startswith("radius:")]
        assert all(name.split(":")[0] in ("reduce", "radius") for name in paths)
    ranks = pl.read_csv(ranking_dir / "ranking.tsv", separator="\t")
    assert ranks.height == 1 and ranks["score"].item() == 0
    rank_manifest = json.loads((ranking_dir / "ranking.manifest.json").read_text())
    assert rank_manifest["ranking_sha256"] == sha256(ranking_dir / "ranking.tsv")
    assert rank_manifest["base_manifest_sha256"] == sha256(ranking_dir / "manifest.json")
    assert rank_manifest["motif_reducer_source_sha256"] == sha256(Path(reducer.__file__))

    out = annotate_repertoires(pairs, reference=release, species="mouse", score_null_dir=null_dir,
                               output_prefix=tmp_path / "calibrated")
    assert out["selection"].select("score", "E_null", "null_tail_count", "call_status").rows() == [
        (0., 1., 1, "no_supported_match"), (None, 0., 0, "no_supported_match")]
    assert out["TRA.selection"]["score"].to_list() == [0., None]
    assert "call_status" not in out["TRA.selection"].columns
    exact_excluded = annotate_repertoires(pairs, reference=release, species="mouse", exclude_exact=True,
                                         output_prefix=tmp_path / "exact-excluded")
    assert exact_excluded["selection"]["score"].to_list() == [None, None]
    assert exact_excluded["TRA.selection"]["score"].to_list() == [None, None]
    with pytest.raises(ValueError, match="exact-hit policy"):
        annotate_repertoires(pairs, reference=release, species="mouse", score_null_dir=null_dir,
                             output_prefix=tmp_path / "incompatible", exclude_exact=True)
    (tmp_path / "collision.selection.tsv").hardlink_to(null_dir / "maxima.tsv")
    with pytest.raises(ValueError, match="output path conflicts"):
        annotate_repertoires(pairs, reference=release, species="mouse", score_null_dir=null_dir,
                             output_prefix=tmp_path / "collision")

    single = tmp_path / "single.tsv"
    pl.DataFrame({"query_id": ["01", "02", "03"], "locus": ["TRA"] * 3,
                  "junction_aa": [" casaaaaaff ", "ZZ", "CASAAAAAFF"], "v_call": [alpha] * 3,
                  "species": ["mouse", "mouse", "human"]}).write_csv(single, separator="\t")
    out = annotate_repertoires(single, reference=release, species="mouse",
                               output_prefix=tmp_path / "single-score")
    assert out["queries"]["status"].to_list() == ["matched", "invalid_query_or_gene", "unselected_species"]
    assert out["selection"].select("source_query_id", "score", "selected_epitope").rows() == [
        ("01", 0., "PEPTIDE"), ("02", None, None), ("03", None, None)]
    ranked = annotate_repertoires([pairs, single], reference=release, species="mouse",
                                  output_prefix=tmp_path / "mixed-ranking")
    assert ranked["manifest"]["score_models"] == ["vdjmatch"]
    assert ranked["selection"]["query_id"].n_unique() == ranked["selection"].height == 5
    assert "call_status" not in ranked["selection"].columns
    with pytest.raises(ValueError, match="null locus"):
        annotate_repertoires(single, reference=release, species="mouse", score_null_dir=null_dir,
                             output_prefix=tmp_path / "wrong-locus")
    single_null = tmp_path / "single-null.tsv"
    first = pl.read_csv(single, separator="\t", schema_overrides={"query_id": pl.String}).head(1)
    pl.concat([first, first.with_columns(pl.lit("04").alias("query_id"))]).write_csv(single_null, separator="\t")
    single_null_dir = tmp_path / "single-null"
    assert replay_paired(SimpleNamespace(queries=single_null, vdjdb=release, null_source="generated",
                                        output_dir=single_null_dir, exclude_exact=False, withhold_peptides=None,
                                        locus="TRA", threads=1)) == 0
    with pytest.raises(ValueError, match="one matching null directory"):
        annotate_repertoires([pairs, single], reference=release, species="mouse",
                             score_null_dir=null_dir, output_prefix=tmp_path / "missing-bank")
    mixed = annotate_repertoires([pairs, single], reference=release, species="mouse",
                                 score_null_dir=[single_null_dir, null_dir],
                                 output_prefix=tmp_path / "mixed-score")
    assert mixed["selection"]["query_id"].n_unique() == mixed["selection"].height == 5
    assert set(mixed["selection"]["locus"]) == {"TRA", "paired"}
    assert mixed["selection"].filter(pl.col("locus") == "TRA")["null_queries"].to_list() == [2] * 3
    assert mixed["selection"].filter(pl.col("locus") == "paired")["null_queries"].to_list() == [1] * 2
    assert mixed["selection"]["E_null"].sum() == 2.
    assert mixed["manifest"]["population_service_calls"] == 3
    assert mixed["TRA.selection"]["source_pair_id"].to_list() == ["007", "008"]
    assert "call_status" not in mixed["TRA.selection"].columns
    explicit = annotate_repertoires([pairs, single], reference=release, species="mouse",
                                    score_tie_policy="abstain", score_null_dir=[null_dir, single_null_dir],
                                    output_prefix=tmp_path / "mixed-explicit")
    assert mixed["selection"].equals(explicit["selection"])
    with pytest.raises(ValueError, match="one matching null directory"):
        annotate_repertoires(single, reference=release, species="mouse", score_null_dir=[],
                             output_prefix=tmp_path / "empty-bank")
    with pytest.raises(ValueError, match="ordinary annotation options"):
        annotate_repertoires(single, reference=release, species="mouse", score_null_dir=single_null_dir,
                             output_prefix=tmp_path / "advanced-with-bank", selection_only=False)

    with pytest.raises(ValueError, match="ordinary annotation options"):
        annotate_repertoires(pairs, reference=reference, species="MusMusculus",
                             output_prefix=tmp_path / "modified", distance_matrix="vdjam")


def test_score_cli_custom_reference_preserves_exact_hit_policy(tmp_path):
    from vdjmatch.cli.__main__ import main

    inputs = Path(__file__).resolve().parents[2] / "examples" / "inputs"
    retained = tmp_path / "retained"
    excluded = tmp_path / "excluded"
    command = [
        "annotate", str(inputs / "cohort" / "sample_a.tsv"), "--locus", "TRB",
        "--vdjdb", str(inputs / "reference.tsv"), "--threads", "1",
    ]
    assert main([*command, "-o", str(retained)]) == 0
    assert main([*command, "-o", str(excluded), "--exclude-exact"]) == 0
    old = pl.read_csv(retained.with_suffix(".selection.tsv"), separator="\t")
    new = pl.read_csv(excluded.with_suffix(".selection.tsv"), separator="\t")
    assert old["score_model"].to_list() == new["score_model"].to_list() == ["vdjmatch", "vdjmatch"]
    assert old["selected_epitope"].to_list() == new["selected_epitope"].to_list() == ["DEMO_A", "DEMO_A"]
    # Ordinary annotation scores through the neighbourhood rule, so the number is the
    # evidence in bits, not a negated distance in substitution-cost units.
    assert old["score"].to_list() == pytest.approx([1.584962500721156] * 2)
    # Neighbourhood bits, not a negated distance: one reference, no competitor, so the
    # enrichment term carries the whole score. The distance that joins it is in the
    # deployed unit -- one maximal substitution is 4 -- which is what makes the two
    # addable; read in native cost units the same pair scored -976.415, a number the
    # enrichment could not move.
    assert new["score"].to_list() == pytest.approx([-0.47744411498048045] * 2)


def test_metadata_paths_relative_to_metadata_and_options(tmp_path, core):
    table(tmp_path / "input.tsv")
    pl.DataFrame({"path": ["input.tsv"], "sample_id": ["007"], "condition": ["x"]}).write_csv(tmp_path / "metadata.tsv", separator="\t")
    out = annotate_repertoires(metadata=tmp_path / "metadata.tsv", reference=REFERENCE,
                              output_prefix=tmp_path / "out")
    assert out["queries"]["sample_id"].to_list() == ["007"]
    assert out["queries"]["condition"].to_list() == ["x"]


def test_single_clone_ids_do_not_invent_pairing(tmp_path, core):
    path = table(tmp_path / "single.tsv")
    pl.read_csv(path, separator="\t", infer_schema_length=0).with_columns(
        pl.lit("007").alias("clone_id")).write_csv(path, separator="\t")
    out = annotate_repertoires(path, reference=REFERENCE, output_prefix=tmp_path / "out")
    assert len(core) == 1 and core[0][0].locus == "TRB"
    assert out["queries"]["clone_id"].to_list() == ["007"]


@pytest.mark.parametrize("threads", [True, -1, 1.5])
def test_invalid_budget_precedes_scoring(tmp_path, core, threads):
    with pytest.raises(ValueError, match="threads"):
        annotate_repertoires(table(tmp_path / "one.tsv"), reference=REFERENCE, threads=threads)
    assert not core


def test_duplicate_names_paths_missing_files_and_unknown_options_fail_first(tmp_path, core):
    a = table(tmp_path / "one.tsv")
    other = tmp_path / "other"; other.mkdir(); b = table(other / "one.tsv")
    for inputs in [[a, a], [a, b], [a, tmp_path / "missing.tsv"]]:
        with pytest.raises((ValueError, FileNotFoundError)):
            annotate_repertoires(inputs, reference=REFERENCE, output_prefix=tmp_path / "out")
    with pytest.raises(ValueError, match="unknown"):
        annotate_repertoires(a, reference=REFERENCE, undefined_option=True)
    assert not core


def test_empty_input_has_typed_standard_outputs(tmp_path, core):
    path = table(tmp_path / "empty.tsv")
    pl.read_csv(path, separator="\t", infer_schema_length=0).head(0).write_csv(path, separator="\t")
    out = annotate_repertoires(path, reference=REFERENCE, output_prefix=tmp_path / "out")
    assert not core
    assert out["queries"].height == out["selection"].height == 0
    assert set(out["output_paths"]) == {"queries", "selection"}


def test_actual_wide_core_preserves_pairs_and_marginal_identities(tmp_path):
    meta = dict(species="HomoSapiens", epitope="E", mhc_a="HLA-A*02:01", mhc_b="B2M", mhc_class="MHCI")
    ref = tmp_path / "reference.tsv"
    pl.DataFrame([dict(gene=locus, cdr3=seq, v=v, complex_id=1, **meta)
        for locus, seq, v in [("TRA", "CAVRDSNYQLIW", "TRAV12-1"),
                              ("TRB", "CASSLGQAYEQYF", "TRBV19")]]).write_csv(ref, separator="\t")
    path = tmp_path / "wide.tsv"
    pl.DataFrame({"clone_id": ["007", "008"], "clonotype_id": ["type-a", "type-b"],
        "query_id": ["q007", "q008"], "junction_aa_alpha": ["CAVRDSNYQLIW", None],
        "junction_aa_beta": ["CASSLGQAYEQYF"] * 2, "v_alpha": ["TRAV12-1", None],
        "v_beta": ["TRBV19"] * 2}).write_csv(path, separator="\t")
    out = annotate_repertoires(path, reference=ref, output_prefix=tmp_path / "out")
    assert out["queries"].height == out["selection"].height == 2
    assert out["queries"]["clone_id"].to_list() == ["007", "008"]
    assert out["queries"]["source_query_ida"].to_list() == ["q007", "q008"]
    assert out["queries"]["source_query_idb"].to_list() == ["q007", "q008"]
    assert {"TRA.selection", "TRB.selection"} <= out.keys()
    for lane in ["TRA", "TRB"]:
        assert set(out[lane + ".selection"]["source_query_id"]) == {"q007", "q008"}
    scored = annotate_repertoires(path, reference=ref, output_prefix=tmp_path / "vdjmatch")
    assert scored["queries"].select("source_pair_id", "status").rows() == [
        ("007", "matched"), ("008", "invalid_alpha_query")]
    assert scored["TRB.selection"].select("source_pair_id", "selected_epitope").rows() == [
        ("007", "E"), ("008", "E")]


@pytest.mark.parametrize("complete", [True, False])
def test_cell_linkage_precedes_shared_clone_identity(tmp_path, core, complete):
    loci = ["TRA", "TRB", "TRA", "TRB"] if complete else ["TRA", "TRB"]
    cells = ["cell-a", "cell-a", "cell-b", "cell-b"] if complete else ["cell-a", "cell-b"]
    path = tmp_path / "cells.tsv"
    pl.DataFrame({"cell_id": cells, "clone_id": ["clone-x"] * len(loci),
        "clonotype_id": ["type-y"] * len(loci), "sequence_id": [str(i) for i in range(len(loci))],
        "locus": loci, "junction_aa": ["CAVF" if x == "TRA" else "CASSF" for x in loci]}).write_csv(path, separator="\t")
    out = annotate_repertoires(path, reference=REFERENCE, output_prefix=tmp_path / "out")
    assert [a.locus for a, _ in core] == ["TRA", "TRB", "paired"] if complete else ["TRA", "TRB"]
    assert out["queries"].height == 2
    assert out["queries"]["clone_id"].to_list() == ["clone-x"] * 2
    assert out["queries"]["pair_id"].to_list() == ["cell-a", "cell-b"]
    if complete:
        assert next(raw for a, raw in core if a.locus == "paired")["clone_id"].n_unique() == 2


def test_output_paths_cannot_overwrite_inputs(tmp_path, core):
    path = table(tmp_path / 'out.queries.tsv')
    before = path.read_bytes()
    with pytest.raises(ValueError, match='output.*input'):
        annotate_repertoires(path, reference=REFERENCE, output_prefix=tmp_path / 'out')
    assert path.read_bytes() == before and not core


@pytest.mark.parametrize('column', ['source_query_id', 'source_sequence_id'])
def test_reserved_source_identity_is_rejected_before_service(tmp_path, core, column):
    path = table(tmp_path / 'one.tsv')
    pl.read_csv(path, separator='\t', infer_schema_length=0).with_columns(
        pl.lit('pretend-source').alias(column)).write_csv(path, separator='\t')
    with pytest.raises(ValueError, match='reserved'):
        annotate_repertoires(path, reference=REFERENCE, output_prefix=tmp_path / 'out')
    assert not core


def test_source_generated_metadata_columns_are_preserved(tmp_path, core):
    path = table(tmp_path / 'one.tsv')
    pl.read_csv(path, separator='\t', infer_schema_length=0).with_columns(
        pl.lit('raw-status').alias('status')).write_csv(path, separator='\t')
    result = annotate_repertoires(path, reference=REFERENCE, output_prefix=tmp_path / 'out')
    assert result['queries']['status'].to_list() == ['matched']
    assert result['queries']['input_status'].to_list() == ['raw-status']


def test_initialized_table_pool_within_default_allocation(tmp_path):
    root = Path(__file__).resolve().parents[2]
    code = """
import sys
import polars as pl
assert pl.thread_pool_size() == 4
from unittest.mock import patch
from vdjmatch import annotate_repertoires
with patch('vdjtools.cores.available_cores', return_value=4), patch('vdjtools.cores.physical_cores', return_value=4):
    result = annotate_repertoires(sys.argv[1], reference=sys.argv[2], output_prefix=sys.argv[3])
assert result['queries'].height == 2
assert result['manifest']['native_threads'] == 4
assert result['manifest']['table_threads'] == 4
"""
    result = subprocess.run([sys.executable, '-c', code,
        str(root / 'examples/inputs/cohort/sample_a.tsv'),
        str(root / 'examples/inputs/reference.tsv'), str(tmp_path / 'initialized')],
        env=dict(os.environ, POLARS_MAX_THREADS='4'), capture_output=True, text=True, timeout=30)
    assert result.returncode == 0, result.stderr


def test_initialized_table_pool_exceeding_library_budget_fails(tmp_path):
    import os
    import subprocess
    import sys
    code = """import polars as pl
assert pl.thread_pool_size()==4
from vdjmatch import annotate_repertoires
try:
    annotate_repertoires('missing.tsv', reference='unused', output_prefix='unwritten', threads=1)
except ValueError as exc:
    assert 'POLARS_MAX_THREADS' in str(exc), str(exc)
else:
    raise AssertionError('oversized pool accepted')
"""
    subprocess.run([sys.executable, '-c', code], cwd=tmp_path,
        env=dict(os.environ, POLARS_MAX_THREADS='4'), timeout=20, check=True)
    assert not list(tmp_path.iterdir())


@pytest.mark.parametrize('role', ['reference', 'metadata', 'symlink'])
def test_all_protected_paths_precede_service(tmp_path, core, role):
    path = table(tmp_path / 'raw.tsv')
    collision = tmp_path / 'out.selection.tsv'
    kwargs = dict(reference=REFERENCE)
    if role == 'reference':
        table(collision)
        kwargs['reference'] = collision
    elif role == 'metadata':
        pl.DataFrame({'path': [str(path)]}).write_csv(collision, separator='\t')
        kwargs['metadata'] = collision
        path = None
    else:
        collision.symlink_to(path)
    with pytest.raises(ValueError, match='output.*input'):
        annotate_repertoires(path, output_prefix=tmp_path / 'out', **kwargs)
    assert not core


def test_metadata_reserved_identity_rejected(tmp_path, core):
    path = table(tmp_path / 'one.tsv')
    metadata = pl.DataFrame({'path': [str(path)], 'source_pair_id': ['pretend']})
    with pytest.raises(ValueError, match='reserved identity'):
        annotate_repertoires(metadata=metadata, reference=REFERENCE, output_prefix=tmp_path / 'out')
    assert not core


@pytest.mark.parametrize('value', ['0', '-1', 'bad', '1.5'])
def test_invalid_explicit_table_budget_rejected(tmp_path, core, monkeypatch, value):
    monkeypatch.setenv('POLARS_MAX_THREADS', value)
    with pytest.raises(ValueError, match='POLARS_MAX_THREADS'):
        annotate_repertoires('missing.tsv', reference=REFERENCE, output_prefix=tmp_path / 'out')
    assert not core


def test_v_fallback_preserves_input_and_reports_ambiguity(tmp_path):
    query = tmp_path / "input.tsv"
    junction = "CASSIRSSYEQYF"
    calls = ["TRBV19", "TRBV19*99", None, "TRAV1-1", "TRBV2,TRBV19"]
    pl.DataFrame({"junction_aa": [junction]*len(calls), "v_call": calls, "locus": ["TRB"]*len(calls)}).write_csv(query, separator="\t")
    reference = Path(__file__).parents[2] / "examples/inputs/reference.tsv"
    result = annotate_repertoires(query, reference=reference, output_prefix=tmp_path/"calls")["queries"]
    assert result["v_call"].to_list() == calls
    assert result["resolved_v_b"].to_list() == ["TRBV19*01"]*3 + [None, None]
    assert result["v_fallback_b"].to_list() == [False, True, True, False, False]
    assert result["v_proposals_b"][1] == 0 and result["v_proposals_b"][2] > 1
    assert result["status"].to_list() == ["matched"]*3 + ["invalid_query_or_gene"]*2
    query.write_text("junction_aa\n" + junction + "\n")
    inferred = annotate_repertoires(query, locus="TRB", reference=reference, output_prefix=tmp_path/"inferred")
    assert inferred["queries"]["resolved_v_b"].item() == "TRBV19*01"


def test_annotation_filters_wide_calls_and_catalogue_spelling(tmp_path):
    inputs = Path(__file__).parents[2] / "examples/inputs"
    query, reference = tmp_path / "wide.tsv", tmp_path / "reference.tsv"
    pl.read_csv(inputs/"paired.tsv", separator="\t").head(1).rename({
        f"{g}_{lane}": f"{g}_call_{lane}" for g in ("v", "j") for lane in ("alpha", "beta")
    }).write_csv(query, separator="\t")
    pl.read_csv(inputs/"reference.tsv", separator="\t").with_columns(
        pl.lit("human").alias("species"), pl.col("cdr3", "epitope").str.to_lowercase(),
        pl.when(pl.col("epitope") == "DEMO_A").then(pl.lit("self")).otherwise(pl.lit("viral")).alias("antigen.species"),
    ).write_csv(reference, separator="\t")
    filters = dict(mhc_a=["HLA-A*02"], mhc_b=["B2M"], mhc_match="compatible", antigen_species=["self"])
    result = annotate_repertoires(query, reference=reference, output_prefix=tmp_path/"out", **filters)
    assert result["manifest"]["reference_filters"] == filters
    assert result["selection"]["selected_epitope"].item() == "DEMO_A"
    assert result["queries"].select("v_calla", "v_callb", "j_calla", "j_callb").row(0) == (
        "TRAV12-1", "TRBV19", "TRAJ33", "TRBJ2-7")
    with pytest.raises(ValueError, match="filtered reference"):
        annotate_repertoires(query, reference=reference, output_prefix=tmp_path/"bad",
                             score_null_dir=tmp_path/"bank", epitope=["demo_a"])
