"""Replay VDJmatch research scores and fixed-reference rankings."""

from pathlib import Path

from . import cpu_budget


def register(subparsers):
    from .score_targets import register as register_fixed_target

    register_fixed_target(subparsers)
    assay = subparsers.add_parser("paired-assay-score", help="Rank one annotated paired-chain assay group")
    assay.add_argument("--distances", type=Path, required=True, help="Square NumPy .npy distance matrix")
    assay.add_argument("--queries", type=Path, required=True, help="TSV with query_id in matrix order")
    assay.add_argument("--exact-hits", type=Path, help="Optional aligned boolean .npy mask")
    assay.add_argument("--output", type=Path, required=True)
    assay.set_defaults(func=assay_main)

    mouse = subparsers.add_parser("mouse-paired-rank",
                                  help="Rank paired mouse queries against a fixed VDJdb release")
    mouse.add_argument("queries", type=Path, help="Paired AIRR query table")
    mouse.add_argument("--vdjdb", type=Path, required=True, help="Local VDJdb release ZIP")
    mouse.add_argument("--exclude-exact", action="store_true",
                       help="Benchmark only: exclude matching paired junctions from score hit lists")
    mouse.add_argument("--threads", type=cpu_budget, default="0")
    mouse.add_argument("--output-dir", type=Path, required=True)
    mouse.set_defaults(func=mouse_paired_main)


def mouse_paired_main(args):
    import json
    from tempfile import TemporaryDirectory
    from types import SimpleNamespace

    from .score import main as score_base
    from ..db.cache import sha256
    from ..evalue import competitive as reducer

    out = args.output_dir
    if out.exists() or out.is_symlink():
        raise ValueError("mouse-paired-rank requires a fresh output directory")
    out.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=out.parent, prefix=".mouse-paired-rank-") as temporary:
        staged = Path(temporary) / "results"
        score_base(SimpleNamespace(queries=args.queries, vdjdb=args.vdjdb, output_dir=staged,
                                   exclude_exact=args.exclude_exact, null_source=None,
                                   withhold_peptides=None, threads=args.threads, species="mouse",
                                   locus="paired", reference_population="curated-benchmark",
                                   maxima_only=False, tie_policy="abstain"))
        rank_path = staged / "ranking.tsv"
        weights = {"support_weight": 0, "conflict_weight": 4}
        paired_main(SimpleNamespace(scores=staged / "base.npz", queries=staged / "queries.tsv",
                                    targets=staged / "targets.tsv", reference=staged / "memberships.tsv",
                                    output=rank_path, **weights))
        (staged / "ranking.manifest.json").write_text(json.dumps({
            "base_manifest_sha256": sha256(staged / "manifest.json"),
            "ranking_sha256": sha256(rank_path),
            "ranking_source_sha256": sha256(Path(__file__)),
            "motif_reducer_source_sha256": sha256(Path(reducer.__file__)),
            **weights,
        }, indent=2) + "\n")
        # Claim the destination exclusively and publish the signed manifests last.
        out.mkdir()
        for path in sorted(staged.iterdir(), key=lambda path: path.suffix == ".json"):
            path.rename(out / path.name)
    return 0


def _read(path, columns):
    import polars as pl

    from ..io.airr import read_table
    frame = read_table(path, columns=list(columns))
    required = pl.col(columns)
    if not frame.height or frame.select(pl.any_horizontal(required.is_null() | (required == "")).any()).item():
        raise ValueError(f"expected nonempty, nonmissing {', '.join(columns)}")
    return frame


def _output(a, inputs, result):
    from ..runner.annotation import _validate_output_paths

    path = _validate_output_paths(a.output, inputs, suffixes=("",))
    path.parent.mkdir(parents=True, exist_ok=True)
    result.write_csv(path, separator="\t")
    return 0


def assay_main(a):
    import numpy as np
    import polars as pl
    from ..evalue.competitive import paired_assay_local_score

    ids = _read(a.queries, ("query_id",))["query_id"]
    if ids.n_unique() != len(ids):
        raise ValueError("query identifiers must be unique")
    distances = np.load(a.distances, allow_pickle=False)
    exact = np.load(a.exact_hits, allow_pickle=False) if a.exact_hits else None
    if not isinstance(distances, np.ndarray) or distances.shape != (len(ids), len(ids)):
        raise ValueError("distance axes must match the query identifiers")
    scores = paired_assay_local_score(distances, exact_hits=exact)
    inputs = [a.queries, a.distances]
    if a.exact_hits:
        inputs.append(a.exact_hits)
    return _output(a, inputs, pl.DataFrame({"query_id": ids, "score": scores}))


def _motifs_from_paired_reference(reference_path, queries, targets):
    """Calculate motif planes and distinct key counts in the supplied axis order."""
    import numpy as np
    import polars as pl
    from ..io.columns import AA_PATTERN
    from ..evalue.competitive import anchored_motif_scores

    chains = ("junction_aa_alpha", "junction_aa_beta")
    memberships = _read(reference_path, ("reference_key", "target", *chains)).unique()
    for frame in (memberships, queries):
        if not frame.select(pl.all_horizontal(
            pl.col(chain).str.contains(AA_PATTERN) for chain in chains
        ).all()).item():
            raise ValueError("paired junctions must contain canonical amino acids")
    if memberships.select("reference_key", *chains).unique().height != memberships["reference_key"].n_unique():
        raise ValueError("each reference key must identify one paired junction")
    if set(memberships["target"]) != set(targets["target"]):
        raise ValueError("reference memberships must cover exactly the target axis")
    if not targets["mhc_class"].is_in(["MHCI", "MHCII"]).all():
        raise ValueError("mhc_class must be MHCI or MHCII")

    counts_by_target = dict(memberships.group_by("target").len().iter_rows())
    counts = np.array([counts_by_target[target] for target in targets["target"]])
    planes = [np.empty((queries.height, targets.height)) for _ in chains]
    for mhc_class in targets["mhc_class"].unique(maintain_order=True):
        columns = np.flatnonzero((targets["mhc_class"] == mhc_class).to_numpy())
        labels = targets["target"][columns].to_list()
        pool = memberships.filter(pl.col("target").is_in(labels))
        for chain, plane in zip(chains, planes, strict=True):
            junctions, inverse = np.unique(queries[chain].to_numpy(), return_inverse=True)
            motif = anchored_motif_scores(pool.select("target", chain).iter_rows(), junctions, labels)
            plane[:, columns] = motif[inverse]
    return planes[0], planes[1], counts


def paired_main(a):
    import numpy as np
    import polars as pl
    from ..evalue.competitive import paired_motif_ranking_scores

    reference = getattr(a, "reference", None)
    query_table = _read(a.queries, ("query_id", "junction_aa_alpha", "junction_aa_beta")
                        if reference else ("query_id",))
    target_table = _read(a.targets, ("target", "mhc_class") if reference else ("target",))
    queries, targets = query_table["query_id"], target_table["target"]
    if queries.n_unique() != len(queries) or targets.n_unique() != len(targets):
        raise ValueError("query and target identifiers must each be unique")
    with np.load(a.scores, allow_pickle=False) as arrays:
        base = arrays["base"]
        motif_keys = ("tra", "trb", "target_key_counts")
        if reference:
            if any(key in arrays for key in motif_keys):
                raise ValueError("--reference requires a score archive without precomputed motifs or key counts")
        else:
            tra, trb, counts = (arrays[key] for key in motif_keys)
        lower = arrays["lower_tier_base"] if "lower_tier_base" in arrays else None
    if base.shape != (len(queries), len(targets)):
        raise ValueError("score axes must match the query and target identifiers")
    if reference:
        tra, trb, counts = _motifs_from_paired_reference(reference, query_table, target_table)
    scores = paired_motif_ranking_scores(base, tra, trb, counts,
                                         support_weight=a.support_weight,
                                         conflict_weight=a.conflict_weight,
                                         lower_tier_base=lower)
    table = pl.DataFrame({
        "query_id": np.repeat(queries.to_numpy(), len(targets)),
        "target": np.tile(targets.to_numpy(), len(queries)),
        "score": scores.ravel(),
    })
    return _output(a, [a.scores, a.queries, a.targets] + ([reference] if reference else []), table)
