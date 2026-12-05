"""`vdjmatch dist` and `vdjmatch cluster` end to end, on a population built to cluster.

The two verbs are one pipeline -- the edge table is the only thing between them -- so they
are exercised together: a distance plane whose radius is known, then DBSCAN over it with
every selection rule and every refusal the knee can raise. 2026-12-04.
"""
import re

import polars as pl
import pytest

from vdjmatch.cli.__main__ import main


def test_static_source_precision_reaches_dist_score_and_exact_radius(tmp_path, capsys):
    import json
    from zipfile import ZipFile
    import numpy as np
    from vdjmatch.match.scoring import load_vdjam, load_vdjam_penalties, STANDARD_RESIDUES

    q, r = "CASSAAAGQYF", "CASSDAAGQYF"
    columns = dict(sequence_id=["q"], locus=["TRB"], v_call=["TRBV19"], j_call=["TRBJ2-7"])
    query = tmp_path / "query.tsv"
    reference = tmp_path / "reference.tsv"
    pl.DataFrame(dict(columns, junction_aa=[q])).write_csv(query, separator="\t")
    pl.DataFrame(dict(columns, junction_aa=[r])).write_csv(reference, separator="\t")
    vdjdb = tmp_path / "vdjdb.zip"
    with ZipFile(vdjdb, "w") as archive:
        archive.writestr("vdjdb.txt",
            "gene\tcdr3\tv\tj\tspecies\tepitope\tmhc_a\tmhc_b\tmhc_class\tcomplex_id\treference_id\n"
            f"TRB\t{r}\tTRBV19\tTRBJ2-7\tHomoSapiens\tDEMO\tHLA-A*02:01\tB2M\tMHCI\tone\tsynthetic\n")
    options = ["--locus", "TRB", "--species", "human", "--threads", "1",
               "--score-position-weighting", "uniform"]
    # A/D has a negative source similarity and a fractional, positive Gram penalty.
    native = 3 * load_vdjam_penalties()[STANDARD_RESIDUES.index("A"), STANDARD_RESIDUES.index("D")]
    assert native != 3 * load_vdjam().penalty("A", "D")
    deployed = native / (1885 / 4)
    for radius, count in [(deployed, 1), (np.nextafter(deployed, 0), 0)]:
        path = tmp_path / f"distance-{count}.tsv"
        assert main(["dist", str(query), "--reference", str(reference), "--radius", repr(float(radius)),
                     "--output", str(path), *options]) == 0
        distances = pl.read_csv(path, separator="\t")
        assert distances.height == count
        if count:
            assert distances["distance"].item() == deployed
    for arm, expected in [(["--neighborhood", "inverse-rank"], -deployed), ([], -deployed)]:
        out = tmp_path / ("neighborhood" if arm else "competitive")
        assert main(["score", str(query), "--vdjdb", str(vdjdb), "--output-dir", str(out), *options, *arm]) == 0
        assert np.load(out / "base.npz")["base"].item() == expected
        assert pl.read_csv(out / "maxima.tsv", separator="\t")["score"].item() == expected
        geometry = json.loads((out / "manifest.json").read_text())["score_geometry"]
        assert geometry["arithmetic"] == "static source-precision VDJAM, float64"
        assert geometry["fixed_gap_and_v_loop_scale"] == 1885
        assert geometry["competitive_distance_units"] == "deployed"
    with pytest.raises(SystemExit):
        main(["score", str(query), "--vdjdb", str(vdjdb), "--output-dir", str(tmp_path / "historical-cutoff"),
              "--locus", "paired", "--species", "human", "--maxima-only", "--tie-policy", "literal"])
    assert "literal-tie cutoff has no calibration" in capsys.readouterr().err

#: Three families of near-identical beta junctions and two singletons far from everything.
#: Within a family the junctions differ by one or two residues, so they fall inside a small
#: radius of each other and outside it of the rest.
FAMILIES = {
    "A": ["CASSLAPGATNEKLFF", "CASSLAPGATNEKLYF", "CASSLAPGSTNEKLFF", "CASSLGPGATNEKLFF"],
    "B": ["CASSQDRGQETQYF", "CASSQDRGQETQYW", "CASSQDRGPETQYF", "CASSQERGQETQYF"],
    "C": ["CSARDRTGNGYTF", "CSARDRTGNGYSF", "CSARDRAGNGYTF", "CSARDPTGNGYTF"],
}
SINGLETONS = ["CAIWGTVSGGYNEQFF", "CASRPTSGLYNSPLHF"]


def _population(tmp_path):
    rows = [{"id": f"{family}{i}", "junction_aa": junction, "v_call": "TRBV7-9*01"}
            for family, members in FAMILIES.items() for i, junction in enumerate(members)]
    rows += [{"id": f"S{i}", "junction_aa": junction, "v_call": "TRBV7-9*01"}
             for i, junction in enumerate(SINGLETONS)]
    path = tmp_path / "population.tsv"
    pl.DataFrame(rows).write_csv(path, separator="\t")
    return path


def _edges(tmp_path, population, radius, name="edges.tsv"):
    out = tmp_path / name
    # The planted families are laid out in the `clipped` unit with a flat junction, which
    # is what these radii mean. 1.5.0 moved the shipped rule to vdjam/cdr12-fmu/auto, so
    # the rule is named here: what is under test is DBSCAN on a known population, not
    # which rule the package ships.
    assert main(["dist", str(population), "--reference", str(population),
                 "--species", "human", "--locus", "TRB", "--radius", str(radius),
                 "--junction-col", "junction_aa", "--v-col", "v_call",
                 "--id-col", "id", "--reference-id-col", "id",
                 "--score-matrix", "clipped", "--score-regions", "cdr12",
                 "--score-position-weighting", "uniform",
                 "--output", str(out)]) == 0
    return out


def _refused(capsys, pattern, call):
    """The top-level parser turns a verb's ValueError into exit 2 with the message on
    stderr, so a refusal is read there rather than from the exception."""
    with pytest.raises(SystemExit):
        call()
    message = capsys.readouterr().err
    assert re.search(pattern, message), message


def _cluster(tmp_path, population, edges, *extra, name="clusters.tsv"):
    out = tmp_path / name
    assert main(["cluster", "--edges", str(edges), "--population", str(population),
                 "--id-col", "id", "--output", str(out), *extra]) == 0
    return pl.read_csv(out, separator="\t")


def test_dist_resolves_default_and_model_specific_substitutions(tmp_path):
    population = _population(tmp_path)
    command = ["dist", str(population), "--reference", str(population), "--threads", "1"]
    for name in ("default", "vdjam", "rearrangement"):
        matrix = [] if name == "default" else ["--score-matrix", name]
        assert main([*command, *matrix, "--output", str(tmp_path / name)]) == 0
    assert (tmp_path / "default").read_bytes() == (tmp_path / "vdjam").read_bytes()
    assert (tmp_path / "rearrangement").read_bytes() != (tmp_path / "vdjam").read_bytes()


def test_the_distance_table_is_symmetric_and_respects_its_radius(tmp_path):
    population = _population(tmp_path)
    pairs = pl.read_csv(_edges(tmp_path, population, 24), separator="\t")
    assert pairs["distance"].max() <= 24
    # Every receptor meets itself at distance zero, and the plane is its own transpose.
    self_pairs = pairs.filter(pl.col("query") == pl.col("reference"))
    assert self_pairs.height == 14 and (self_pairs["distance"] == 0).all()
    forward = {(q, r): d for q, r, d in pairs.iter_rows()}
    assert all(forward[r, q] == d for (q, r), d in forward.items() if (r, q) in forward)


def test_a_wider_radius_keeps_a_superset_of_the_pairs(tmp_path):
    population = _population(tmp_path)
    narrow = pl.read_csv(_edges(tmp_path, population, 8, "narrow.tsv"), separator="\t")
    wide = pl.read_csv(_edges(tmp_path, population, 40, "wide.tsv"), separator="\t")
    assert narrow.height < wide.height
    kept = {(q, r) for q, r, _ in narrow.iter_rows()}
    assert kept <= {(q, r) for q, r, _ in wide.iter_rows()}


def test_an_explicit_eps_recovers_the_three_families(tmp_path):
    population = _population(tmp_path)
    edges = _edges(tmp_path, population, 40)
    table = _cluster(tmp_path, population, edges, "--eps", "12", "--min-points", "3")
    assignment = dict(table.iter_rows())
    # The singletons have no third neighbour within eps, so they are noise and absent.
    assert not {"S0", "S1"} & set(assignment)
    for family, members in FAMILIES.items():
        labels = {assignment.get(f"{family}{i}") for i in range(len(members))}
        assert len(labels) == 1 and None not in labels, (family, labels)
    assert len(set(assignment.values())) == 3


def test_min_points_two_is_single_linkage_and_one_is_refused(tmp_path, capsys):
    population = _population(tmp_path)
    edges = _edges(tmp_path, population, 40)
    linked = _cluster(tmp_path, population, edges, "--eps", "12", "--min-points", "2")
    assert linked.height >= 12
    _refused(capsys, "minPts",
             lambda: _cluster(tmp_path, population, edges, "--eps", "12", "--min-points", "1"))


def test_an_eps_past_the_search_radius_is_refused_because_neighbourhoods_are_truncated(tmp_path, capsys):
    population = _population(tmp_path)
    edges = _edges(tmp_path, population, 12)
    _refused(capsys, "exceeds the search radius",
             lambda: _cluster(tmp_path, population, edges, "--eps", "30", "--search-radius", "12"))


def test_a_censored_curve_refuses_a_knee_rather_than_reading_the_cut(tmp_path, capsys):
    """Most of the population has no k-th neighbour inside a tiny radius, so the curve
    stops before it turns and its maximum is the cut, not a knee."""
    population = _population(tmp_path)
    edges = _edges(tmp_path, population, 4)
    _refused(capsys, "cut before it",
             lambda: _cluster(tmp_path, population, edges, "--min-points", "4",
                              "--max-censored", "0.1"))


def test_the_knee_names_which_degeneracy_refused_it(tmp_path, capsys):
    population = _population(tmp_path)
    edges = _edges(tmp_path, population, 40)
    _refused(capsys, "no knee|exact zeros|straight line",
             lambda: _cluster(tmp_path, population, edges, "--min-points", "2"))


def test_an_edge_endpoint_outside_the_population_is_refused(tmp_path, capsys):
    population = _population(tmp_path)
    edges = _edges(tmp_path, population, 40)
    smaller = tmp_path / "smaller.tsv"
    pl.read_csv(population, separator="\t").head(4).write_csv(smaller, separator="\t")
    _refused(capsys, "not in the population",
             lambda: _cluster(tmp_path, smaller, edges, "--eps", "12"))


def test_a_missing_identity_column_is_named(tmp_path, capsys):
    population = _population(tmp_path)
    edges = _edges(tmp_path, population, 40)
    _refused(capsys, "absent from the population",
             lambda: _cluster(tmp_path, population, edges, "--eps", "12", "--id-col", "clone_id"))


def test_dist_refuses_to_overwrite_and_names_a_missing_column(tmp_path, capsys):
    population = _population(tmp_path)
    existing = _edges(tmp_path, population, 12)
    with pytest.raises(FileExistsError, match="fresh output path"):
        main(["dist", str(population), "--reference", str(population), "--species", "human",
              "--locus", "TRB", "--junction-col", "junction_aa", "--v-col", "v_call",
              "--output", str(existing)])
    _refused(capsys, "cdr3_aa", lambda: main(
        ["dist", str(population), "--reference", str(population), "--species", "human",
         "--locus", "TRB", "--junction-col", "cdr3_aa", "--v-col", "v_call",
         "--output", str(tmp_path / "unused.tsv")]))


def test_an_empty_side_is_refused(tmp_path, capsys):
    population = _population(tmp_path)
    empty = tmp_path / "empty.tsv"
    pl.read_csv(population, separator="\t").head(0).write_csv(empty, separator="\t")
    _refused(capsys, "nonempty", lambda: main(
        ["dist", str(empty), "--reference", str(population), "--species", "human",
         "--locus", "TRB", "--junction-col", "junction_aa", "--v-col", "v_call",
         "--output", str(tmp_path / "none.tsv")]))


def test_a_paired_population_is_scored_over_both_chains(tmp_path):
    rows = [{"id": f"P{i}", "junction_aa_alpha": alpha, "v_call_alpha": "TRAV12-2*01",
             "junction_aa_beta": beta, "v_call_beta": "TRBV7-9*01"}
            for i, (alpha, beta) in enumerate(zip(
                ["CAVNRDDKIIF", "CAVNRDDKIVF", "CAVSGGSNYKLTF"], FAMILIES["A"]))]
    population = tmp_path / "paired.tsv"
    pl.DataFrame(rows).write_csv(population, separator="\t")
    out = tmp_path / "paired-edges.tsv"
    assert main(["dist", str(population), "--reference", str(population), "--species", "human",
                 "--locus", "paired", "--junction-col", "junction_aa_beta",
                 "--v-col", "v_call_beta", "--alpha-junction-col", "junction_aa_alpha",
                 "--alpha-v-col", "v_call_alpha", "--id-col", "id",
                 "--reference-id-col", "id", "--output", str(out)]) == 0
    pairs = pl.read_csv(out, separator="\t")
    assert (pairs.filter(pl.col("query") == pl.col("reference"))["distance"] == 0).all()
    # P0 and P1 differ in one alpha residue and one beta residue; P2 differs in both
    # chains wholesale, so the paired distance orders them that way.
    reach = {(q, r): d for q, r, d in pairs.iter_rows()}
    assert reach["P0", "P1"] < reach["P0", "P2"]


def test_the_radius_can_be_left_unset(tmp_path):
    population = _population(tmp_path)
    out = tmp_path / "all-pairs.tsv"
    assert main(["dist", str(population), "--reference", str(population), "--species", "human",
                 "--locus", "TRB", "--junction-col", "junction_aa", "--v-col", "v_call",
                 "--id-col", "id", "--reference-id-col", "id", "--output", str(out)]) == 0
    assert pl.read_csv(out, separator="\t").height > 14


def test_a_radius_that_admits_no_pair_writes_an_empty_table_rather_than_nothing(tmp_path):
    """A query with no reference inside the radius is still a query that was asked. The
    table is written with its header so the next stage reads a population of zero edges
    rather than a missing file."""
    population = _population(tmp_path)
    out = tmp_path / "none.tsv"
    assert main(["dist", str(population), "--reference", str(population), "--species", "human",
                 "--locus", "TRB", "--radius", "-1", "--junction-col", "junction_aa",
                 "--v-col", "v_call", "--id-col", "id", "--reference-id-col", "id",
                 "--output", str(out)]) == 0
    pairs = pl.read_csv(out, separator="\t")
    assert pairs.height == 0
    assert pairs.columns == ["query", "reference", "distance"]


def test_the_scoring_matrix_reaches_the_native_engine(tmp_path):
    """`--score-matrix` has to be handed to the engine as well as to the prepared
    context, or the two disagree about the table and the engine refuses the mismatch."""
    population = _population(tmp_path)
    out = tmp_path / "mj.tsv"
    assert main(["dist", str(population), "--reference", str(population), "--species", "human",
                 "--locus", "TRB", "--junction-col", "junction_aa", "--v-col", "v_call",
                 "--id-col", "id", "--reference-id-col", "id", "--score-matrix", "mj",
                 "--output", str(out)]) == 0
    mj = pl.read_csv(out, separator="\t")
    deployed = pl.read_csv(_edges(tmp_path, population, 10_000, "deployed.tsv"), separator="\t")
    assert (mj.filter(pl.col("query") == pl.col("reference"))["distance"] == 0).all()
    # A different substitution table is a different geometry, not a rescaling of one.
    assert mj["distance"].to_list() != deployed["distance"].to_list()


def test_an_explicit_eps_is_still_held_to_the_search_radius(tmp_path, capsys):
    """`--eps-factor` scales a selected knee; an eps given outright is not scaled, but
    both are refused above the radius the edges were built at."""
    population = _population(tmp_path)
    edges = _edges(tmp_path, population, 40)
    table = _cluster(tmp_path, population, edges, "--eps", "12", "--min-points", "3",
                     "--search-radius", "40")
    assert table.height > 0
    _refused(capsys, "exceeds the search radius",
             lambda: _cluster(tmp_path, population, edges, "--eps", "41",
                              "--search-radius", "40", name="over.tsv"))
