"""Group a receptor population into clusters, by density rather than by a threshold.

Reads the long query/reference/distance table `vdjmatch dist` writes, so the distance
is the run's declared scoring rule and this verb never compares two receptors itself.
That also means the pipeline composes: one `dist` supports every clustering below its
search radius, with no distance recomputed.

The method is DBSCAN. A threshold graph's connected components merge two groups on one
bridging edge; DBSCAN chains only through dense points, so it does not. The radius is
chosen by the Kneedle knee of the k-distance curve unless one is given outright, and
both the rule and the resolved value are reported.
"""
from pathlib import Path



def register(subparsers):
    parser = subparsers.add_parser("cluster", help=__doc__.splitlines()[0])
    parser.add_argument("--edges", type=Path, required=True,
                        help="long query/reference/distance table from `vdjmatch dist`")
    parser.add_argument("--population", type=Path, required=True,
                        help="every receptor in the population, one row each; a receptor "
                             "no edge reaches is noise, never silently absent")
    parser.add_argument("--id-col", default="receptor_id")
    parser.add_argument("--geometry", default="mutual-reachability",
                        choices=("raw", "length-normalised", "mutual-reachability"),
                        help="what the radius is measured in; none of these adds a "
                             "parameter. 'mutual-reachability', the default, raises each "
                             "pair to the larger of the two points' core distances -- "
                             "HDBSCAN's transform -- so one eps behaves as a locally "
                             "adaptive one where the catalogue's density varies between "
                             "targets, which it does several-fold within a single lane. "
                             "Measured at matched retention over 65 (cohort, retention) "
                             "cells across 13 cohorts it gains 0.0443 adjusted Rand on "
                             "'raw', better in 48 of them, for 0.0266 purity. "
                             "'length-normalised' divides each pair by the mean compared "
                             "junction length, because a point's k-distance rises with "
                             "length while the pair distance does not -- long junctions "
                             "are sparser, not scored larger -- so the resolved eps is a "
                             "cost per residue. 'raw' is the rule's own distance and is "
                             "the preserved baseline every earlier clustering was read "
                             "at. Because mutual reachability only ever raises a "
                             "distance it censors the k-distance curve sooner, so build "
                             "the edges wider for it than for 'raw'")
    parser.add_argument("--junction-col", default="junction_aa",
                        help="junction column of --population, read only by "
                             "--geometry length-normalised")
    parser.add_argument("--alpha-junction-col", default=None,
                        help="second junction column for a paired population; both "
                             "chains are scored, so both count toward the length")
    parser.add_argument("--min-points", type=int, default=2,
                        help="points within eps, the point itself included, that make "
                             "it core -- DBSCAN's minPts. Two asks for one neighbour and "
                             "is exactly single linkage; separation begins at three")
    parser.add_argument("--max-censored", type=float, default=0.25,
                        help="largest share of the population allowed to have no k-th "
                             "neighbour inside the search radius before the k-distance "
                             "curve is called censored and the knee refused")
    parser.add_argument("--eps-factor", type=float, default=None,
                        help="the knee is scaled by this fraction, because the raw knee "
                             "sits above the density scale that separates antigens. "
                             "Defaults to the value `mir.bench.metrics.cluster` records "
                             "for the same correction. Ignored when --eps is given")
    parser.add_argument("--eps", type=float, default=None,
                        help="the radius, in the rule's distance units. Omit to take the "
                             "Kneedle knee of the k-distance curve of this population")
    parser.add_argument("--search-radius", type=float, default=None,
                        help="the radius the edge table was built at. An eps above it "
                             "would read truncated neighbourhoods, so it is refused")
    parser.add_argument("--method", default="dbscan", choices=("dbscan", "hdbscan"),
                        help="'dbscan', the default and the baseline every recorded "
                             "clustering was read at, cuts the hierarchy at one eps. "
                             "'hdbscan' keeps whichever clusters persist longest over the "
                             "whole range instead, which is what a population dense at "
                             "several scales needs; it adds no parameter, since "
                             "min_cluster_size is --min-points. Needs the diagnostics "
                             "extra.")
    parser.add_argument("--pgen-features", type=Path, default=None,
                        help="prepared inclusive Hamming-one generation probabilities "
                             "(parquet, junction_aa + pgen). Adds an 'enrichment' column "
                             "per receptor and 'cluster_enrichment' per cluster: observed "
                             "neighbours over the mass the rearrangement model puts in "
                             "that neighbourhood, which separates a receptor whose "
                             "neighbours were selected from one whose junction is simply "
                             "generic. It gates nothing on its own -- the score is "
                             "reported and the caller decides, because a cut in absolute "
                             "units would need the radius expressed as a Hamming "
                             "equivalent, which the scoring rule does not supply.")
    parser.add_argument("--output", type=Path, required=True)
    parser.set_defaults(func=main)
    return parser


def main(args):
    import numpy as np
    import polars as pl

    from ..cluster.density import (
        EPS_FACTOR, MIN_POINTS, NOISE, censored_fraction, dbscan,
        k_distance_curve, kneedle, length_normalised, mutual_reachability,
    )

    from ..io.airr import read_table
    population = read_table(args.population)
    if args.id_col not in population.columns:
        raise ValueError(f"{args.id_col} absent from the population")
    if population[args.id_col].null_count() or population[args.id_col].n_unique() != population.height:
        raise ValueError("population receptor IDs must be unique and non-null")
    from ..io.columns import junction_column
    if args.geometry == "length-normalised" or args.pgen_features is not None:
        junction = junction_column(population, args.junction_col)
    order = {key: i for i, key in enumerate(population[args.id_col].cast(pl.String).to_list())}
    count = population.height

    edges = (read_table(args.edges)
               .with_columns(pl.col("query", "reference").cast(pl.String), pl.col("distance").cast(pl.Float64))
               .filter(pl.col("query") != pl.col("reference")))
    missing = (set(edges["query"]) | set(edges["reference"])) - set(order)
    if missing:
        raise ValueError(f"{len(missing)} edge endpoints are not in the population")

    # Ascending neighbours per point, so the k-th distance is a lookup and the eps
    # restriction later is a prefix rather than a rescan.
    edges = edges.sort("distance")
    grouped = edges.group_by("query", maintain_order=True).agg("reference", "distance")
    distances = [np.empty(0) for _ in range(count)]
    neighbours = [np.empty(0, dtype=np.int64) for _ in range(count)]
    for row in grouped.iter_rows(named=True):
        index = order[row["query"]]
        distances[index] = np.asarray(row["distance"], dtype=np.float64)
        neighbours[index] = np.asarray([order[r] for r in row["reference"]], dtype=np.int64)

    if args.min_points < MIN_POINTS:
        raise ValueError(f"--min-points is DBSCAN's minPts and counts the point itself, "
                         f"so it must be at least {MIN_POINTS}")

    # The geometry transforms the edge list once, before the curve is read, so the knee,
    # the censoring check and DBSCAN itself all speak the same units.
    cap = args.search_radius
    if args.geometry == "length-normalised":
        columns = [junction] + ([junction_column(population, args.alpha_junction_col)]
                                         if args.alpha_junction_col else [])
        for column in columns:
            if column not in population.columns:
                raise ValueError(f"--geometry length-normalised needs {column} in the "
                                 f"population to measure the compared length")
        lengths = np.zeros(count, dtype=np.float64)
        for column in columns:
            lengths += population[column].fill_null("").str.len_chars().to_numpy()
        if not lengths.all():
            raise ValueError("--geometry length-normalised needs every receptor to carry "
                             "a junction; one of them is empty")
        distances, neighbours = length_normalised(distances, neighbours, lengths)
        if cap is not None:
            # A pair just beyond the raw radius divides by at most the largest mean
            # length in the population, so below that quotient no neighbourhood can be
            # missing an edge the search did not return.
            cap /= float(lengths.max())
    elif args.geometry == "mutual-reachability":
        distances, neighbours = mutual_reachability(distances, neighbours,
                                                    args.min_points - 1)
        # The transform only ever raises a distance, so an eps inside the raw radius
        # still reads complete neighbourhoods.
    # minPts counts the point itself; these rows do not, so the deciding distance is
    # the (minPts - 1)-th other neighbour. See `k_distance_curve`.
    curve = k_distance_curve(distances, args.min_points - 1)
    rule = "given"
    eps = args.eps
    factor = EPS_FACTOR if args.eps_factor is None else args.eps_factor
    if eps is None:
        rule = f"kneedle x {factor:g}"
        censored = censored_fraction(curve)
        if censored > args.max_censored:
            raised = ("" if args.geometry != "mutual-reachability" else
                      " Mutual reachability only ever raises a distance, so it censors "
                      "sooner than --geometry raw does on the same edges; a radius that "
                      "sufficed there will not suffice here.")
            raise ValueError(
                f"{censored:.1%} of the population has no {args.min_points - 1}-th neighbour "
                f"inside the search radius under --geometry {args.geometry}, so the "
                f"k-distance curve is cut before it turns and its knee would be an "
                f"artefact of where the search stopped.{raised} "
                f"Rebuild the edges at a larger `dist --radius`, or pass --eps and say so.")
        eps = kneedle(curve)
        if not np.isfinite(eps):
            from ..cluster.density import MIN_STRENGTH
            from ..match.geometry import kneedle_strength
            finite = curve[np.isfinite(curve)]
            floor = float(np.min(finite)) if finite.size else float("nan")
            median = float(np.median(finite)) if finite.size else float("nan")
            strength = kneedle_strength(finite) if finite.size >= 3 else 0.
            zeros = float(np.mean(finite == floor)) if finite.size else float("nan")
            cap = args.search_radius if args.search_radius is not None else "unstated"
            why = (f"it deviates {strength:.3f} from a straight line, below the "
                   f"{MIN_STRENGTH:g} a knee has to clear, so its maximum is where the "
                   f"search cut the curve off at radius {cap} rather than a turn in the "
                   f"data, and the radius it gives would merge the population into one "
                   f"cluster"
                   if strength < MIN_STRENGTH else
                   f"its turn falls inside the run of {zeros:.1%} exact zeros at the head "
                   f"of the curve -- points carrying {args.min_points - 1} identical "
                   f"neighbours -- so the radius would be the floor ({floor:g}) and "
                   f"DBSCAN would reduce to exact matching while reporting a selected "
                   f"radius")
            raise ValueError(
                f"the k-distance curve has no knee, so eps cannot be selected from this "
                f"population: {why}. Its median k-distance is {median:g} against a "
                f"search radius of {cap}. Rebuild the edges at a larger `dist --radius` "
                f"so the turn falls inside the search, reduce the population to distinct "
                f"junctions if the zero head is duplicates, try another --geometry, or "
                f"pass --eps and say so")
        eps *= factor
    if cap is not None and eps > cap:
        units = ("" if args.geometry == "raw" else
                 f" in {args.geometry} units, from a raw radius of {args.search_radius:g}")
        raise ValueError(
            f"eps {eps} exceeds the search radius {cap:g}{units} the edges were "
            "built at, so the neighbourhoods are truncated")

    if getattr(args, "method", "dbscan") == "hdbscan":
        from ..cluster.density import hdbscan
        labels = hdbscan(distances, neighbours, eps, args.min_points)
    else:
        labels = dbscan(distances, neighbours, eps, args.min_points)
    clustered = labels != NOISE
    table = population.select(args.id_col).with_columns(
        cluster=pl.Series("cluster", np.where(clustered, labels, NOISE)))
    if args.pgen_features is not None:
        from ..cluster.density import cluster_enrichment, neighbourhood_enrichment
        if junction not in population.columns:
            raise ValueError(f"--pgen-features needs {args.junction_col} in --population "
                             "to join the prepared masses; name it with --junction-col")
        features = (read_table(args.pgen_features, columns=["junction_aa", "pgen"])
                      .unique(subset="junction_aa"))
        mass = (population.select(pl.col(junction).alias("junction_aa"))
                          .join(features, on="junction_aa", how="left")["pgen"].to_numpy())
        enrichment = neighbourhood_enrichment(distances, eps, mass)
        table = table.with_columns(
            enrichment=pl.Series("enrichment", enrichment),
            cluster_enrichment=pl.Series("cluster_enrichment",
                                         cluster_enrichment(labels, enrichment)))
        print(f"enrichment: prepared mass covers {int(np.isfinite(mass).sum())} of "
              f"{count} receptors; the rest score inf and are never gated out for it")
    args.output.parent.mkdir(parents=True, exist_ok=True)
    table.filter(pl.col("cluster") != NOISE).write_csv(args.output, separator="\t")
    print(f"{getattr(args, 'method', 'dbscan')}[{args.geometry}]: eps {eps:g} ({rule}), min-points {args.min_points} -> "
          f"{int(clustered.sum())} of {count} receptors in "
          f"{int(len(set(labels[clustered])))} clusters -> {args.output}")
    return 0
