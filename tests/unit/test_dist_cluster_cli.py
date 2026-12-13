"""`vdjmatch dist` and `vdjmatch cluster` end to end, on a population built to cluster.

The two verbs are one pipeline -- the edge table is the only thing between them -- so they
are exercised together: a distance plane whose radius is known, then DBSCAN over it with
every selection rule and every refusal the knee can raise. 2026-12-04.
"""
import re
from types import SimpleNamespace

import polars as pl
import pytest

from vdjmatch.cli.__main__ import main


def test_contextual_source_precision_reaches_dist_score_and_exact_radius(tmp_path, capsys):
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
    #
    # The oracle takes the unit from the *continuous* context, which is the one the
    # deployed float64 path scores with and which keeps the exact ceiling. The integer
    # table's unit is that value rounded onto the int32 grid the counting kernel needs;
    # asserting against it would pin the float path to the other path's rounding.
    from vdjmatch.match.geometry import precompute_v_loop_distances

    unit = precompute_v_loop_distances(species="human", matrix="vdjam",
                                       continuous_vdjam=True)["distance_units"][0]
    from vdjmatch.match.junction_prior import JunctionPrior
    from importlib.resources import files
    prior = JunctionPrior.from_counts(files("vdjmatch.resources") / "junction-prior",
                                      species="human", locus="TRB")
    qr, rr = prior.endpoint_rows_batch([q, r])
    native = 1.5 * (qr[4, STANDARD_RESIDUES.index("D")] + rr[4, STANDARD_RESIDUES.index("A")])
    assert native != 3 * load_vdjam_penalties()[STANDARD_RESIDUES.index("A"), STANDARD_RESIDUES.index("D")]
    assert native != 3 * load_vdjam().penalty("A", "D")
    deployed = native / (unit / 4)
    for radius, count in [(deployed, 1), (np.nextafter(deployed, 0), 0)]:
        path = tmp_path / f"distance-{count}.tsv"
        assert main(["dist", str(query), "--reference", str(reference), "--radius", repr(float(radius)),
                     "--output", str(path), *options]) == 0
        distances = pl.read_csv(path, separator="\t")
        assert distances.height == count
        if count:
            assert distances["distance"].item() == deployed
    for arm in (["--neighborhood", "inverse-rank"], []):
        out = tmp_path / ("named" if arm else "default")
        assert main(["score", str(query), "--vdjdb", str(vdjdb), "--output-dir", str(out), *options, *arm]) == 0
        assert np.load(out / "base.npz")["base"].item() == -deployed
        assert pl.read_csv(out / "maxima.tsv", separator="\t")["score"].item() == -deployed
        geometry = json.loads((out / "manifest.json").read_text())["score_geometry"]
        assert geometry["junction_prior"]["projection"] == "pair-relative-loss"
        assert geometry["fixed_gap_and_v_loop_scale"] == unit
        # The integer grid rounds that exact ceiling onto itself: one table, two
        # representations, and only the float one scores.
        from vdjmatch.match.geometry import distance_units

        assert distance_units()[0] == round(unit)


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
                 "--score-matrix", "vdjam", "--score-regions", "cdr12",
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
    """A degenerate k-distance curve must be named, not silently given an eps.

    The planted families no longer produce one: the deployed table resolves 193 distinct
    substitution costs, so their k-distance curve has a clean knee at every radius. The
    retired capped table pinned 89.5 % of residue pairs to one cost, which is what used to
    manufacture the ties this refusal path exists for. A population of identical junctions
    makes the curve exactly zero regardless of the table.
    """
    rows = [{"id": f"D{i}", "junction_aa": "CASSLGQAYEQYF", "v_call": "TRBV7-9*01"}
            for i in range(8)]
    population = tmp_path / "degenerate.tsv"
    pl.DataFrame(rows).write_csv(population, separator="\t")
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
    out = tmp_path / "rearrangement.tsv"
    assert main(["dist", str(population), "--reference", str(population), "--species", "human",
                 "--locus", "TRB", "--junction-col", "junction_aa", "--v-col", "v_call",
                 "--id-col", "id", "--reference-id-col", "id", "--score-matrix", "rearrangement",
                 "--output", str(out)]) == 0
    arm = pl.read_csv(out, separator="\t")
    deployed = pl.read_csv(_edges(tmp_path, population, 10_000, "deployed.tsv"), separator="\t")
    assert (arm.filter(pl.col("query") == pl.col("reference"))["distance"] == 0).all()
    # A different substitution table is a different geometry, not a rescaling of one.
    assert arm["distance"].to_list() != deployed["distance"].to_list()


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


def test_length_normalisation_makes_one_radius_mean_a_cost_per_residue():
    import numpy as np

    from vdjmatch.match.cluster import length_normalised

    # Two pairs at the same raw cost, one between short junctions and one between long.
    # Raw, they are the same neighbour; per residue, the long pair is much the closer.
    distances = [np.array([12., 12.]), np.array([12.]), np.array([12.])]
    neighbours = [np.array([1, 2]), np.array([0]), np.array([0])]
    lengths = np.array([10., 10., 30.])
    scaled, ids = length_normalised(distances, neighbours, lengths)
    # Point 0 sees 2 (mean length 20, so 0.6) before 1 (mean length 10, so 1.2), and the
    # neighbour ids are re-sorted with the values rather than left in the old order.
    np.testing.assert_allclose(scaled[0], [0.6, 1.2])
    np.testing.assert_array_equal(ids[0], [2, 1])
    np.testing.assert_allclose(scaled[2], [0.6])


def test_mutual_reachability_only_raises_and_isolates_a_point_of_unmeasurable_density():
    import numpy as np

    from vdjmatch.match.cluster import mutual_reachability

    # 0 and 1 sit in a dense pocket; 2 reaches 0 at the same raw distance but has no
    # second neighbour of its own, so its core distance is infinite.
    distances = [np.array([1., 5.]), np.array([1., 6.]), np.array([5.])]
    neighbours = [np.array([1, 2]), np.array([0, 2]), np.array([0])]
    raised, ids = mutual_reachability(distances, neighbours, 2)
    # core: point 0 -> 5, point 1 -> 6, point 2 -> inf.
    np.testing.assert_allclose(raised[0], [6., np.inf])
    np.testing.assert_array_equal(ids[0], [1, 2])
    assert np.isinf(raised[2]).all()
    # The transform never lowers a distance, which is why an eps inside the raw search
    # radius still reads a complete neighbourhood.
    for before, after in zip(distances, raised):
        assert (np.sort(after) >= np.sort(before)).all()


def test_the_cluster_verb_reports_which_geometry_resolved_the_radius(tmp_path, capsys):
    import polars as pl

    from vdjmatch.cli.cluster import main

    # Two tight triples far apart, the second written with junctions three times longer.
    points = [("a", "CASSLF"), ("b", "CASSLY"), ("c", "CASSLW"),
              ("d", "CASSLFCASSLFCASSLF"), ("e", "CASSLYCASSLFCASSLF"),
              ("f", "CASSLWCASSLFCASSLF")]
    population = tmp_path / "pop.tsv"
    pl.DataFrame({"receptor_id": [p for p, _ in points],
                  "junction_aa": [j for _, j in points]}).write_csv(population, separator="\t")
    rows = []
    for group in (("a", "b", "c"), ("d", "e", "f")):
        for one in group:
            for other in group:
                if one != other:
                    rows.append((one, other, 3.))
    for one in ("a", "b", "c"):
        for other in ("d", "e", "f"):
            rows += [(one, other, 20.), (other, one, 20.)]
    edges = tmp_path / "edges.tsv"
    pl.DataFrame(rows, schema=["query", "reference", "distance"],
                 orient="row").write_csv(edges, separator="\t")

    # The radius is given rather than read off a knee: this fixture's k-distance curve is
    # flat by construction, and what is under test is the geometry and its units. Within
    # a triple the raw distance is 3 and the compared lengths are 6 and 18, so the same
    # separation sits at 5 raw units and at 0.6 units per residue.
    labels = {}
    for geometry, eps in (("raw", 5.), ("length-normalised", .6),
                          ("mutual-reachability", 5.)):
        out = tmp_path / f"{geometry}.tsv"
        main(SimpleNamespace(edges=edges, population=population, id_col="receptor_id",
                             geometry=geometry, junction_col="junction_aa",
                             alpha_junction_col=None, min_points=3, max_censored=0.5,
                             eps_factor=None, eps=eps, search_radius=24.,
                             pgen_features=None, output=out))
        assert f"dbscan[{geometry}]" in capsys.readouterr().out
        table = pl.read_csv(out, separator="\t")
        labels[geometry] = {r["receptor_id"]: r["cluster"] for r in table.iter_rows(named=True)}
    # Every geometry keeps the two triples apart; what differs is the unit the radius is
    # quoted in, so the grouping is the invariant worth pinning. Under the raw distance
    # the per-residue radius 0.6 would have merged everything, which is the point.
    for geometry, found in labels.items():
        assert len(found) == 6, geometry
        assert found["a"] == found["b"] == found["c"], geometry
        assert found["d"] == found["e"] == found["f"], geometry
        assert found["a"] != found["d"], geometry


def test_a_normalised_radius_is_held_to_the_search_radius_in_its_own_units(tmp_path):
    import polars as pl

    from vdjmatch.cli.cluster import main

    population = tmp_path / "pop.tsv"
    pl.DataFrame({"receptor_id": ["a", "b"],
                  "junction_aa": ["CASSLF", "CASSLFCASSLFCASSLF"]}).write_csv(
        population, separator="\t")
    edges = tmp_path / "edges.tsv"
    pl.DataFrame([("a", "b", 3.), ("b", "a", 3.)],
                 schema=["query", "reference", "distance"],
                 orient="row").write_csv(edges, separator="\t")
    # A raw radius of 24 over a longest compared length of 18 admits at most 1.333 units
    # per residue before a pair the search never returned could fall inside eps.
    call = dict(edges=edges, population=population, id_col="receptor_id",
                geometry="length-normalised", junction_col="junction_aa",
                alpha_junction_col=None, min_points=2, max_censored=0.5,
                eps_factor=None, search_radius=24., pgen_features=None,
                output=tmp_path / "out.tsv")
    with pytest.raises(ValueError, match=r"length-normalised units, from a raw radius"):
        main(SimpleNamespace(**call, eps=1.5))
    main(SimpleNamespace(**call, eps=1.))


def test_the_vectorised_dbscan_reproduces_the_reference_scan_label_for_label():
    import numpy as np

    from vdjmatch.match.cluster import NOISE, dbscan

    def reference(neighbours, indices, eps, k):
        """The seed-order scan the vectorised form replaces, kept as the oracle."""
        count = len(neighbours)
        within = [ids[dist <= eps] for dist, ids in zip(neighbours, indices)]
        core = np.array([ids.size >= k - 1 for ids in within])
        labels = np.full(count, NOISE, dtype=np.int64)
        cluster = 0
        for seed in range(count):
            if not core[seed] or labels[seed] != NOISE:
                continue
            labels[seed] = cluster
            frontier = [seed]
            while frontier:
                point = frontier.pop()
                for other in within[point]:
                    if labels[other] == NOISE:
                        labels[other] = cluster
                        if core[other]:
                            frontier.append(other)
            cluster += 1
        return labels

    rng = np.random.default_rng(20261210)
    for count in (40, 120):
        # A random symmetric distance with a few tight pockets, so the radius sweep
        # below walks the whole range from all-noise to one component.
        raw = rng.random((count, count)) * 10
        raw = np.minimum(raw, raw.T)
        centres = rng.choice(count, size=4, replace=False)
        for centre in centres:
            members = rng.choice(count, size=8, replace=False)
            for one in members:
                for other in members:
                    raw[one, other] = raw[other, one] = rng.random()
        np.fill_diagonal(raw, 0.)
        neighbours, indices = [], []
        for point in range(count):
            keep = np.flatnonzero(np.arange(count) != point)
            order = np.argsort(raw[point, keep], kind="stable")
            neighbours.append(raw[point, keep][order])
            indices.append(keep[order])
        for k in (2, 3, 5):
            for eps in np.linspace(0.05, 9.5, 25):
                mine = dbscan(neighbours, indices, float(eps), k)
                theirs = reference(neighbours, indices, float(eps), k)
                np.testing.assert_array_equal(mine, theirs, err_msg=f"{count=} {k=} {eps=}")


def test_numeric_looking_ids_round_trip_as_distinct_keys(tmp_path):
    population = tmp_path / "population.tsv"
    population.write_text("id\tjunction_aa\tv_call\n01\tCASSLGQAYEQYF\tTRBV7-9\n1\tCASSLGQAYEQYF\tTRBV7-9\n")
    edges = _edges(tmp_path, population, 40)
    _cluster(tmp_path, population, edges, "--eps", "1", "--min-points", "2")
    result = pl.read_csv(tmp_path / "clusters.tsv", separator="\t", infer_schema=False)
    assert result["id"].to_list() == ["01", "1"]
