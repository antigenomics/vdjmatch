r"""Draw a declared null background from the rearrangement model that made the receptors.

The open-set release gate asks how often the complete pipeline -- score, target selection,
abstention -- emits a final call for a query that means nothing. Answering it needs a
population of receptors that are real rearrangements and carry no specificity, and the
rearrangement model is exactly the thing that produces those: ancestral sampling over the
same Bayes net whose marginals the generation probability reads off.

The sampler is ``vdjtools.model.generate``; nothing is reimplemented here. What this verb
adds is the packaging the gate needs -- the flat query table ``vdjmatch score`` reads, and
a receipt pinning the model identity, the engine and the seed, so the background is a
declared input rather than an anonymous file of sequences.

The second declared background is an observed control repertoire rather than a draw, and
it is read through the same verb so both arrive at the gate in one shape, with one receipt
contract. ``--from-control`` normalises it with ``evalue.mock_reference.control_events``,
which is the module that already owns reading a raw control into junction/V/J events.

The paired null is an independent draw per chain, paired at random, which is the author's
fixed definition: a genuinely paired null would need a pairing model, and assuming one
would put structure into the background that the gate is supposed to measure against. An
observed control is paired the same way, because its chains were never observed together
either -- the two files are separate repertoires.
"""
from pathlib import Path

#: Loci drawn for each background, in the order their streams are taken.
LOCI = {"TRA": ("TRA",), "TRB": ("TRB",), "paired": ("TRA", "TRB")}


def register(subparsers):
    parser = subparsers.add_parser(
        "background", help="draw a declared null background from the rearrangement model")
    parser.add_argument("--species", choices=("human", "mouse"), default="human")
    parser.add_argument("--locus", choices=tuple(LOCI), default="TRB")
    parser.add_argument("-n", "--queries", dest="queries", type=int, default=None,
                        help="receptors to draw; for a paired background this many pairs. "
                             "Required for a generated background; with --from-control it "
                             "subsamples, and the whole control is used when it is omitted")
    parser.add_argument("--seed", type=int, required=True,
                        help="required, not defaulted: a background with no recorded seed "
                             "cannot be redrawn, and an unpinned background is not a "
                             "declared input")
    parser.add_argument("--from-control", type=Path, action="append", dest="controls",
                        help="observed control repertoire to declare instead of drawing "
                             "one; give it once per locus, alpha first for a paired "
                             "background")
    parser.add_argument("--model-source", default=None,
                        help="bundled model to draw from; the organism's default otherwise")
    parser.add_argument("--output-dir", type=Path, required=True,
                        help="fresh directory for queries.tsv and its receipt")
    parser.set_defaults(func=main)
    return parser


def _draw(species, locus, count, seed, source):
    """One chain's draw, as the sampler returns it. Unproductive rearrangements are
    rejected at the source rather than filtered after, so ``count`` rows come back."""
    from vdjtools.model import load_bundled
    from vdjtools.model.generate import generate
    from ..evalue.control import _organism

    organism = _organism(species)
    source = source or ("olga" if organism == "human" else "arda")
    model = load_bundled(locus, source, organism=organism, collapse=False)
    return generate(model, count, seed=seed, productive_only=True), source


def _declare(path, species, locus, count, seed):
    """An observed control repertoire as junction/V/J events, subsampled if asked.

    Read abundance is deliberately not carried: the gate counts receptors the rule was
    asked about, and a clonotype seen a thousand times is still one receptor to search.
    """
    import polars as pl
    from ..db.cache import sha256
    from ..evalue.mock_reference import control_events

    raw = pl.read_csv(path, separator="\t", infer_schema_length=0)
    events = control_events(raw, species=species, locus=locus).select(
        pl.col("junction_aa"), pl.col("v").alias("v_call"))
    if count is not None and count < events.height:
        events = events.sample(count, shuffle=True, seed=seed)
    return events, dict(path=str(path), sha256=sha256(path), rows=raw.height,
                        events=events.height, reader="evalue.mock_reference.control_events",
                        seed=seed if count is not None else None)


def main(args):
    import json
    import polars as pl
    from ..db.cache import sha256
    from ..evalue.mock_reference import _pgen_model_identity

    loci = LOCI[args.locus]
    controls = args.controls or []
    if controls and len(controls) != len(loci):
        raise ValueError(f"a {args.locus} background needs {len(loci)} --from-control path(s)")
    if not controls and args.queries is None:
        raise ValueError("a generated background needs -n")
    if args.queries is not None and args.queries < 1:
        raise ValueError("a background needs at least one query")
    tag = f"{args.species}-{args.locus}-" + ("control" if controls else "null")
    rows, models = [], {}
    for offset, locus in enumerate(loci):
        # Each chain gets its own stream, so the alpha draw does not depend on how many
        # beta receptors were asked for and the two can be compared across runs.
        if controls:
            drawn, models[locus] = _declare(controls[offset], args.species, locus,
                                            args.queries, args.seed + offset)
        else:
            drawn, source = _draw(args.species, locus, args.queries, args.seed + offset,
                                  args.model_source)
            models[locus] = dict(_pgen_model_identity(args.species, locus, source=source),
                                 engine="reference", seed=args.seed + offset)
        pair = pl.lit(tag + "-") + pl.int_range(drawn.height, dtype=pl.UInt32).cast(pl.String)
        rows.append(drawn.select(
            pair.alias("pair_id"),
            (pair + pl.lit("_" + locus)).alias("query_id"),
            pl.lit(locus).alias("locus"), pl.lit(args.species).alias("species"),
            pl.col("junction_aa"), pl.col("v_call")))
    # One row per chain, as the long AIRR query table `vdjmatch score` reads; the two rows
    # of a paired null share a pair_id, which is the whole of the pairing. Two controls of
    # unequal depth pair only as far as the shorter one reaches.
    if len(rows) > 1:
        keep = min(frame.height for frame in rows)
        rows = [frame.head(keep) for frame in rows]
    queries = pl.concat(rows, how="vertical").sort("pair_id", "locus")

    args.output_dir.mkdir(parents=True, exist_ok=True)
    table = args.output_dir / "queries.tsv"
    queries.write_csv(table, separator="\t")
    (args.output_dir / "manifest.json").write_text(json.dumps({
        "background": tag, "species": args.species, "locus": args.locus,
        "sampling_unit": "paired receptor" if args.locus == "paired" else "receptor",
        "source": "control" if controls else "generated",
        "queries": queries.height // len(loci), "rows": queries.height, "seed": args.seed,
        "pairing": "independent per-chain draws paired at random" if args.locus == "paired" else None,
        "sampler": None if controls else "vdjtools.model.generate",
        "productive_only": None if controls else True,
        "models": models, "queries_sha256": sha256(table),
    }, indent=2, sort_keys=True) + "\n")
    print(f"{tag}: {queries.height // len(loci)} queries, {queries.height} rows -> {table}")
    return 0
