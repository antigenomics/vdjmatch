"""vdjmatch command-line interface.

Subcommands:
  update     fetch/cache the latest VDJdb release
  annotate   VDJmatch peptide–MHC evidence for single and paired receptors
  match      annotate query sample(s) against VDJdb (E-values + ranked hits + epitope summary)
  first-hit  global first-hit control calibration
  search     native sequence batch search with positional row identities
  precursor  T-cell precursor frequency and unseen-junction diversity for a set of TCRs

``match`` writes hit, candidate, call, descriptive summary and ingestion TSV tables,
plus a JSON run manifest. Calls preserve query rows and identify ambiguous/no-hit cases.
Paired mode reports same-complex candidate evidence and descriptive pair counts.

``precursor`` writes one TSV, one row per group, and needs the optional extra:
  pip install 'vdjmatch[precursor]'
"""

from __future__ import annotations

import argparse
import sys
import time
from pathlib import Path

from ..config import Params


def __getattr__(name):
    """Keep numerical imports lazy until CLI resource budgets are selected."""
    import importlib

    if name in globals():
        return globals()[name]
    if name in {"db", "match"}:
        value = importlib.import_module(f"vdjmatch.{name}")
    elif name == "annotate_sample":
        value = importlib.import_module("vdjmatch.runner.multisample").annotate_sample
    else:
        raise AttributeError(name)
    globals()[name] = value
    return value


def _flat_table(frame):
    """Encode nested reference metadata as JSON cells for a flat TSV."""
    import polars as pl

    return frame.with_columns(
        *[
            pl.struct(c).struct.json_encode().alias(c)
            for c, t in frame.schema.items()
            if t.is_nested()
        ]
    )


def _cmd_update(a: argparse.Namespace) -> int:
    db = __getattr__("db")
    # With no --pin, the pinned reference rather than whatever is newest, so two
    # unpinned runs a month apart cache the same catalogue. --pin latest opts out.
    path = db.fetch_latest(asset=a.asset, pin=a.pin or db.reference_tag(),
                           force=a.force, cache=a.cache)
    print(f"VDJdb {a.asset} cached at {path}")
    _prepare_reference(path, asset=a.asset, threads=a.threads)
    return 0


def _prepare_reference(path, *, asset="default", species=None, threads=4):
    from ..db.index import load_or_build_index

    index, profiles, manifest = load_or_build_index(
        path, asset=asset, species=species, threads=threads)
    print(f"Reference index: {manifest['artifact_path']}")
    print(f"Epitope/pMHC profiles: {Path(manifest['artifact_path']) / 'profiles.tsv'} "
          f"({profiles.height:,} rows)")
    print(f"Marginal alpha/beta classes: {Path(manifest['artifact_path']) / 'joint-profiles.tsv'}")
    return index, profiles, manifest


def _cmd_index(a: argparse.Namespace) -> int:
    path = a.vdjdb
    if path is None:
        path = __getattr__("db").fetch_latest(asset=a.asset, pin=a.pin or __getattr__("db").reference_tag(),
                                              cache=a.cache)
    _prepare_reference(path, asset=a.asset, species=a.species, threads=a.threads)
    return 0


def _cmd_annotate(a: argparse.Namespace) -> int:
    if a.control and a.background == 'vdjdb-other':
        if (getattr(a, "score_model", "auto") == "vdjmatch" or getattr(a, "score_null_dir", None)
                or getattr(a, "score_tie_policy", "abstain") == "literal"):
            raise ValueError("VDJmatch annotation does not use the legacy --control kernel path")
        from .combined import main
        return main(a)
    if (a.mock_replicates != 200 or a.seed != 0 or a.evidence_type or a.min_score
            or (a.fpr != .01 and not getattr(a, "score_null_dir", None))):
        raise ValueError('Mock draws and evidence filters require --control with the default background. '
                         'The FPR option also accepts --score-null-dir.')
    from ..runner.annotation import annotate_repertoires

    options = vars(a).copy()
    for name in ("cmd", "func", "sample", "metadata", "vdjdb", "output_prefix",
                 "locus", "species", "threads", "mock_replicates", "seed", "fpr", "evidence_type", "min_score"):
        options.pop(name, None)
    annotate_repertoires(a.sample, metadata=a.metadata, reference=a.vdjdb,
        output_prefix=a.output_prefix, locus=a.locus, species=a.species,
        threads=a.threads, score_target_fpr=a.fpr, **options)
    return 0


def _peak_rss_gb() -> float:
    """Peak resident set in GB (macOS reports ru_maxrss in bytes, Linux in KiB)."""
    if sys.platform == "win32":
        import ctypes as C
        from ctypes import wintypes as W
        class Memory(C.Structure):
            _fields_ = [("cb", W.DWORD), ("faults", W.DWORD)] + [
                (name, C.c_size_t) for name in (
                    "peak", "working", "quota_peak_paged", "quota_paged",
                    "quota_peak_nonpaged", "quota_nonpaged", "pagefile", "peak_pagefile")]
        kernel = C.WinDLL("kernel32", use_last_error=True)
        kernel.GetCurrentProcess.restype = W.HANDLE
        query = C.WinDLL("psapi", use_last_error=True).GetProcessMemoryInfo
        query.argtypes = [W.HANDLE, C.POINTER(Memory), W.DWORD]
        memory = Memory()
        memory.cb = C.sizeof(memory)
        if not query(kernel.GetCurrentProcess(), C.byref(memory), memory.cb):
            raise C.WinError(C.get_last_error())
        return memory.peak / 1e9
    import resource
    rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    rss_bytes = rss if sys.platform == "darwin" else rss * 1024
    return rss_bytes / 1e9


# match flags whose JSON-config value is overridable from the CLI; sentinel default -> "not passed".
_PARAM_FLAGS = (
    "scope",
    "matrix",
    "min_score",
    "match_v",
    "match_j",
    "evalue",
    "align",
    "species",
    "locus",
    "threads",
)


def _resolve_params(a: argparse.Namespace) -> Params:
    """Start from defaults or ``--config`` JSON, then apply any explicitly-passed CLI flag."""
    params = Params.from_json(a.config) if a.config else Params.defaults()
    for field in _PARAM_FLAGS:
        v = getattr(a, field, None)
        if v is not None:  # argparse.SUPPRESS -> absent unless passed
            setattr(params, field, v)
    params.validate()
    return params


def _cmd_match(a: argparse.Namespace) -> int:
    import dataclasses
    import importlib.metadata
    import json
    import polars as pl
    from ..db.cache import sha256

    db, match = __getattr__("db"), __getattr__("match")
    annotate_sample = __getattr__("annotate_sample")
    p = _resolve_params(a)
    reference_format = getattr(a, "reference_format", "vdjdb")
    if reference_format == "labels":
        configured = json.loads(Path(a.config).read_text()) if a.config else {}
        if not hasattr(a, "species") and "species" not in configured:
            p.species = "any"
        if not hasattr(a, "evalue") and "evalue" not in configured:
            p.evalue = bool(getattr(a, "control", None) or getattr(a, "fresh_control", False))
    search_mode = getattr(a, "search_mode", "fixed")
    max_radius = getattr(a, 'max_radius', 5)
    if search_mode != 'ball' and max_radius != 5:
        raise ValueError('--max-radius requires --search-mode ball')
    if search_mode == "unified":
        requested_matrix = getattr(a, "matrix", None)
        if requested_matrix is None and a.config:
            requested_matrix = json.loads(Path(a.config).read_text()).get("matrix")
        if requested_matrix not in {None, "none"}:
            raise ValueError("unified mode defines its own geometry; explicit matrix overrides are unsupported")
        p.matrix = "none"
    if getattr(a, "unified_distance", None) is not None and search_mode != "unified":
        raise ValueError("--unified-distance requires --search-mode unified")
    paired = getattr(a, "paired", False)
    if paired and p.locus is not None:
        raise ValueError("--locus selects a single chain; omit it with --paired")
    paired_marginals = getattr(a, 'paired_marginals', False)
    if paired_marginals and (not paired or search_mode not in {'fixed','ball'}):
        raise ValueError('--paired-marginals requires --paired and fixed or ball mode')
    if search_mode != "fixed":
        if p.scope != "1,0,0,1":
            raise ValueError("--scope applies to fixed mode; ball mode defines its own search")
        p.align = False
    raw_paths = {}
    supplied_controls = getattr(a, "control", None) or []
    if (supplied_controls or getattr(a, "fresh_control", False)) and not p.evalue:
        raise ValueError("raw controls require calibration; omit --no-evalue")
    for specification in supplied_controls:
        locus, separator, path = specification.partition("=")
        if not separator or locus not in {"TRA", "TRB"} or not path:
            raise ValueError("--control requires TRA=TABLE or TRB=TABLE")
        if locus in raw_paths:
            raise ValueError(f"duplicate raw control for {locus}")
        raw_paths[locus] = path
    names = []
    for sample in a.samples:
        name = Path(sample).name
        if name.endswith(".gz"):
            name = name[:-3]
        name = Path(name).stem
        names.append(name)
    if len(set(names)) != len(names):
        raise ValueError("sample output names collide; use distinct input basenames")
    reference = a.vdjdb
    if reference is None and reference_format == "labels":
        raise ValueError("--reference-format labels requires --reference")
    if reference is None:
        reference = db.fetch_latest(
            asset=a.asset, pin=a.pin or db.reference_tag(), cache=getattr(a, "cache", None)
        )
    reference_species = None if p.species == "any" else p.species
    control_species = getattr(a, "control_species", None) or reference_species
    if p.evalue and control_species is None:
        raise ValueError(
            "--species any with calibration requires --control-species human or mouse"
        )
    reference_filters = {
        k: getattr(a, k, None)
        for k in (
            "epitope",
            "mhc_a",
            "mhc_b",
            "mhc_match",
            "reference_id",
            "exclude_reference_ids",
            "evidence_type",
        )
    }
    if p.locus is not None:
        reference_filters["gene"] = p.locus
    if getattr(a, 'epitope_profiles', False) and not getattr(a, 'fresh_reference', False):
        raise ValueError('match --epitope-profiles requires --fresh-reference')
    from ..db.index import load_or_build_index
    if reference_format == "labels":
        if getattr(a, 'epitope_profiles', False):
            raise ValueError("--epitope-profiles requires --reference-format vdjdb")
        from ..api import Annotator
        index = Annotator.from_labels(reference, locus=p.locus, species=reference_species,
                                      min_score=p.min_score, **reference_filters)._index
        index_manifest = dict(identity=dict(source=db.provenance(reference)), fresh=True)
    elif getattr(a, 'fresh_reference', False):
        fresh = db.load(reference, asset=a.asset, species=reference_species,
            min_score=p.min_score, **reference_filters)
        pooling = None
        if getattr(a, 'epitope_profiles', False):
            from .epitope import pool_epitopes
            fresh, pooling = pool_epitopes(fresh, min_records=1)
        index = match.VdjdbIndex.build(fresh)
        index_manifest = dict(identity=dict(source=db.provenance(reference)), fresh=True,
            epitope_profiles=pooling)
    else:
        index, _, index_manifest = load_or_build_index(
            reference,
            asset=a.asset,
            species=reference_species,
            threads=p.threads,
            min_score=p.min_score,
            **reference_filters,
        )
    vdj = index.reference
    print(
        f"{'Reference' if reference_format == 'labels' else 'VDJdb'}: {vdj.height:,} observations; indexed loci {index.genes}",
        file=sys.stderr,
    )
    reference_provenance = index_manifest["identity"]["source"]
    controls, control_provenance = None, {}
    if supplied_controls or getattr(a, "fresh_control", False):
        from ..evalue.control import raw_background

        controls = {}
        for locus, path in raw_paths.items():
            controls[locus], control_provenance[locus] = raw_background(
                locus, control_species, path, labelled=p.match_v or p.match_j
            )
        if getattr(a, "fresh_control", False) and "TRB" not in controls and "TRB" in index.genes:
            controls["TRB"], control_provenance["TRB"] = raw_background(
                "TRB", control_species
            )
    matrix = match.load_vdjam() if p.matrix == "vdjam" else ""
    Path(a.output_prefix).parent.mkdir(parents=True, exist_ok=True)
    p.to_json(f"{a.output_prefix}.params.json")
    # The scorer settings say what rule was applied; the receipt beside them says by which
    # build and against which catalogue, which is the question a table raises months later.
    from .. import provenance

    provenance.stamp(a.output_prefix, reference=reference if isinstance(reference, (str, Path)) else None)
    for sample, name in zip(a.samples, names):
        t0 = time.perf_counter()
        res = annotate_sample(
            index,
            sample,
            scope=p.scope,
            matrix=matrix or None,
            species=control_species,
            with_evalue=p.evalue,
            match_v=p.match_v,
            match_j=p.match_j,
            align=p.align,
            threads=p.threads,
            progress=a.verbose,
            source=getattr(a, "input_format", "auto"),
            sequence_convention=getattr(a, "sequence_convention", None),
            locus=(p.locus or (index.genes[0] if len(index.genes) == 1 else None)) if not paired else None,
            paired=getattr(a, "paired", False),
            link=getattr(a, "link", None),
            control=controls,
            exclude_exact=getattr(a, "exclude_exact", False),
            search_mode=search_mode,
            unified_distance=(getattr(a, "unified_distance", None) or "edit"),
            retain_hits=not getattr(a, 'no_hit_table', False),
            paired_marginals=paired_marginals,
            max_radius=max_radius,
        )
        for kind, frame in res.items():
            if kind == "hits" and getattr(a, "no_hit_table", False):
                continue
            _flat_table(frame).write_csv(
                f"{a.output_prefix}.{name}.{kind}.txt", separator="\t"
            )
        manifest = {
            "reference": reference_provenance,
            "reference_format": reference_format,
            "fresh_reference": index_manifest.get("fresh", getattr(a, "fresh_reference", False)),
            "sample": {"sha256": sha256(Path(sample))},
            "software": {
                pkg: importlib.metadata.version(pkg)
                for pkg in ["vdjmatch", "seqtree", "vdjtools", "polars", "scipy"]
            },
            "parameters": dataclasses.asdict(p),
            "reference_filters": reference_filters,
            "epitope_profiles": index_manifest.get('epitope_profiles'),
            "control_species": control_species,
            "controls": control_provenance,
            "search_mode": search_mode,
            "unified_model": {"estimator": "background-mass-v1", "distance": (getattr(a, "unified_distance", None) or "edit"),
                "short_scope": "5,2,2,5", "long_matrix": "blosum62", "long_cutoff_scales": 5,
                "gap_open_scales": 2, "gap_extend_scales": 1, "gap_positions": [3, 4, -4, -3],
                "routing": "none; selected component evaluated over all lengths", "experimental": True} if search_mode == "unified" else None,
            "radii": list(range(1, max_radius+1)) if search_mode == "ball" else None,
            "ball_model": {
                "max_radius": max_radius,
                "max_insertions": min(max_radius,2),
                "max_deletions": min(max_radius,2),
                "weighted_search_batches_per_locus": max_radius if matrix else 1,
                "adaptive_radius_selection": False,
            } if search_mode == "ball" else None,
            "exclude_exact": getattr(a, "exclude_exact", False),
            "input_format": getattr(a, "input_format", "auto"),
            "sequence_convention": getattr(a, "sequence_convention", None)
            or "producer-defined junction",
            "paired": getattr(a, "paired", False),
            "paired_marginals": paired_marginals,
            "paired_scope_model": {
                "axes": ["linked", "TRA", "TRB"],
                "linked_radius": "maximum of per-chain edit counts; separate per-chain budgets",
                "linked_ranking": "existing unique-junction-pair exponential mass",
                "marginal_ranking": "existing per-chain NED over full reference including unlinked records",
                "label_assignment": "linked positive maxima first; otherwise union of supported marginal maxima",
                "linked_calibration": "unavailable; E/p_enrichment remain null",
                "selection_calibration": "unavailable; final independent-pair empirical calibration remains required",
                "native_capability": "Index.search_paired_batch_consume with skip_empty",
                "control_memory": "existing compatible finite-cap histograms; custom/other geometries may materialize control hits",
                "detailed_hits": False,
            } if paired_marginals else None,
            "paired_calibration_model": {
                "method": "four_category_cp_upper_bound_plus_binomial_tail",
                "delta": 1e-6,
                "assumptions": "fixed predicate; IID marginal categories and target pairs; independent background chains; target/control independence",
                "deduplicated_controls_establish_iid": False,
                "unconditional_calibration_claim": False,
            } if getattr(a, "paired", False) and not paired_marginals and getattr(a, "exclude_exact", False) and p.evalue and search_mode == "fixed" else None,
            "link": getattr(a, "link", None),
            "resources": {
                "native_threads": p.threads,
                "polars_pool_threads": pl.thread_pool_size(),
                "parallel_layers": "serial samples, sequential native and table stages",
            },
            "wall_seconds": time.perf_counter() - t0,
            "process_peak_rss_gb": _peak_rss_gb(),
            "ingestion": res["ingestion"].to_dicts()[0]
            if "ingestion" in res and res["ingestion"].height
            else {},
            "reference_counts": {
                "rows": vdj.height,
                "searchable_rows": int(vdj["reference_valid"].sum())
                if "reference_valid" in vdj.columns
                else vdj.height,
            },
            "outputs": {kind: frame.height for kind, frame in res.items()},
        }
        Path(f"{a.output_prefix}.{name}.manifest.json").write_text(
            json.dumps(manifest, indent=2) + "\n"
        )
        if a.verbose:
            elapsed = manifest["wall_seconds"]
            n_queries = res["calls"].height
            print(
                f"[{name}] {elapsed:.3f}s; {n_queries / max(elapsed, 1e-9):,.0f} queries/s; "
                f"process peak RSS {manifest['process_peak_rss_gb']:.3f} GB",
                file=sys.stderr,
            )
        print(
            f"[{name}] {res.get('hits', pl.DataFrame()).height} hit rows -> {a.output_prefix}.{name}.*",
            file=sys.stderr,
        )
    return 0


#: VDJdb species -> the recombination-model organism that scores it. Scoring one species' junctions
#: against another's model does not error and does not produce zeros -- mouse VDJdb against the
#: human model returns a finite `F` for every group, a median 0.157x of the right answer with an
#: 11x spread across epitopes, so it corrupts the ranking and not just the scale. Silent and
#: plausible is the worst failure mode available, hence the guard.
_MODEL_ORGANISM = {
    "HomoSapiens": "human",
    "MusMusculus": "mouse",
    "MacacaMulatta": "monkey",
}


def _cmd_precursor(a: argparse.Namespace) -> int:
    import polars as pl

    db = __getattr__("db")

    from ..precursor import summarise

    # `olga` ships human only; mouse lives under `arda`. Switch rather than fail, since there is no
    # mouse model in the default set for the user to have meant.
    if a.organism != "human" and a.source == "olga":
        a.source = "arda"
        print(
            f"note: --organism {a.organism} has no model in 'olga'; using --source arda",
            file=sys.stderr,
        )

    if a.vdjdb or not a.samples:
        want = _MODEL_ORGANISM.get(a.species)
        if want and want != a.organism:
            raise SystemExit(
                f"--species {a.species} needs --organism {want}, but --organism is "
                f"{a.organism!r}. Scoring {a.species} junctions against the {a.organism} "
                f"recombination model runs without error and returns a plausible number that is "
                f"wrong by a factor which varies between epitopes, so it is refused rather than "
                f"warned about.\n"
                f"  run: vdjmatch precursor --vdjdb --species {a.species} --organism {want}"
            )
        frame = db.load(a.table, asset="slim", species=a.species, pin=a.pin)
        if a.mhc_class:
            frame = frame.filter(pl.col("mhc_class") == a.mhc_class)
        if not frame.height:
            raise SystemExit(
                f"VDJdb returned 0 records for species={a.species!r} "
                f"mhc_class={a.mhc_class!r} -- note species is 'HomoSapiens', "
                "not 'human'"
            )
        junction_col, group_col = "cdr3", a.group_by or "epitope"
        chain_col = a.chain_col or "gene"
        capture_col = None if a.no_unseen else (a.capture_col or "reference_id")
        label = f"VDJdb ({frame.height:,} records)"
    else:
        sep = "," if a.samples[0].endswith(".csv") else "\t"
        frame = pl.concat(
            [pl.read_csv(s, separator=sep, infer_schema_length=0) for s in a.samples],
            how="vertical_relaxed",
        )
        junction_col, group_col = a.junction_col, a.group_by
        chain_col, capture_col = a.chain_col, (None if a.no_unseen else a.capture_col)
        label = f"{len(a.samples)} file(s) ({frame.height:,} rows)"
    print(f"scoring {label}", file=sys.stderr)

    t0 = time.perf_counter()
    out = summarise(
        frame,
        junction_col=junction_col,
        group_col=group_col,
        chain_col=chain_col,
        capture_col=capture_col,
        locus=a.locus,
        source=a.source,
        organism=a.organism,
        r=a.radius,
        alpha=a.alpha,
        q=a.q,
        n_cells=a.n_cells,
        compartment=a.compartment,
        n_eff=a.n_eff,
        selection=("auto" if a.selection == "auto" else float(a.selection)),
        min_junctions=a.min_junctions,
        threads=a.threads,
        progress=a.verbose,
    )
    Path(a.output).parent.mkdir(parents=True, exist_ok=True)
    out.write_csv(a.output, separator="\t")
    print(
        f"{out.height} group(s) -> {a.output} in {time.perf_counter() - t0:.1f}s "
        f"(peak RSS {_peak_rss_gb():.2f} GB)",
        file=sys.stderr,
    )
    if a.q == 1.0:
        print(
            "note: q=1 -> F is an uncalibrated model mass; only its ranking is meaningful. "
            "Pass --q to apply a selection constant.",
            file=sys.stderr,
        )

    # Report observed zero mass for the selected weights without assuming its cause.
    if "n_zero_pgen" in out.columns and "n_junctions" in out.columns:
        z, n = int(out["n_zero_pgen"].sum()), int(out["n_junctions"].sum())
        if z and n and z / n >= 0.01:
            print(
                f"note: {z:,}/{n:,} junctions ({100 * z / n:.1f}%) score Pgen exactly 0 under "
                f"--source {a.source} and contribute nothing to any mass. Check the selected "
                f"model coverage and input junctions. Per-group counts are in the n_zero_pgen column.",
                file=sys.stderr,
            )
    return 0


_EXAMPLES = """\
examples:
  vdjmatch update                                  # cache the latest VDJdb primary/legacy reference
  vdjmatch annotate sample.tsv                      # rank peptide–MHC targets with VDJmatch
  vdjmatch match -o run/out --match-v --no-evalue *.tsv         # match V gene too, write under run/
  vdjmatch match --scope 2,1,1,2 --threads 8 s.tsv  # wider search budget, 8 threads
  vdjmatch precursor --vdjdb -o pre.txt             # precursor frequency per VDJdb epitope
  vdjmatch precursor tcrs.tsv --group-by epitope    # ... or for your own grouped TCR table
"""


_PRECURSOR_EPILOG = """\
examples:
  vdjmatch precursor --vdjdb -o pre.txt                    # every VDJdb epitope, both chains
  vdjmatch precursor --vdjdb --min-junctions 10 -r 2       # well-sampled epitopes, radius 2
  vdjmatch precursor tcrs.tsv --group-by epitope --locus TRA
  vdjmatch precursor --vdjdb --q 9.41 --n-eff 1e8          # calibrated F, plus P(>=k precursors)
  vdjmatch precursor --vdjdb --n-eff 1e8 --selection auto   # seen/unseen clonotypes, measured Q

notes:
  Sequences must be JUNCTIONS (Cys104..Phe/Trp118 inclusive), not IMGT CDR3s -- VDJdb's column is
  named `cdr3` but holds junctions. Anchor-stripped input is dropped and counted in `n_dropped`.
  `--q` is the selection constant carrying a generation probability to a repertoire frequency;
  left at 1 the reported F is a raw model mass whose ranking, not scale, is meaningful.
"""


class _VersionAction(argparse.Action):
    """Report the whole stack, not just this package.

    A result produced by vdjmatch depends on the native search core and the ingestion
    and recombination models as much as on this code, and a reproduction recipe that
    names only one of the four cannot be replayed. Each line is best effort: a missing
    optional dependency prints as absent rather than failing the command.
    """

    def __call__(self, parser, namespace, values, option_string=None):
        import importlib.metadata as metadata

        from .. import __version__

        print(f"vdjmatch {__version__}")
        for name in ("seqtree", "vdjtools", "arda-mapper", "polars", "scipy"):
            try:
                print(f"  {name} {metadata.version(name)}")
            except metadata.PackageNotFoundError:
                print(f"  {name} not installed")
        try:
            from ..db.vdjdb import reference_tag

            print(f"  vdjdb reference {reference_tag()}")
        except Exception as exc:                                  # pragma: no cover - defensive
            print(f"  vdjdb reference unresolved ({exc.__class__.__name__})")
        parser.exit()


def build_parser() -> argparse.ArgumentParser:
    """The complete command-line parser, with every subcommand registered.

    Split out of ``main`` so the documentation can be checked against what is
    actually registered rather than against a hand-maintained list.
    """
    p = argparse.ArgumentParser(
        prog="vdjmatch",
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=_EXAMPLES,
    )
    # Eager, so `vdjmatch --version` answers before the required subcommand is enforced.
    # Without it the parser replied "the following arguments are required: cmd", which is
    # not an answer to the question anyone asks first of an installed tool.
    # dest and default suppressed, as argparse's own version action does: the annotation
    # runner forwards the parsed namespace as scorer options, so an extra `version` key
    # there is rejected as an unknown option by every annotate invocation.
    p.add_argument("--version", "-V", action=_VersionAction, nargs=0,
                   dest=argparse.SUPPRESS, default=argparse.SUPPRESS,
                   help="print vdjmatch, its pinned dependency stack and the reference tag")
    sub = p.add_subparsers(dest="cmd", required=True)

    up = sub.add_parser("update", help="fetch/cache the latest VDJdb release")
    up.add_argument(
        "--asset",
        default="default",
        choices=["slim", "full", "default", "primary", "legacy", "airr"],
        help="bundle/table role (default: primary, historical long fallback)",
    )
    up.add_argument("--cache", default=None, help="reference download directory")
    up.add_argument("--threads", type=int, default=0, help="native indexing threads (0 = automatic, all allocated physical cores)")
    up.add_argument(
        "--pin", default=None, help="pin a specific release tag (default: latest)"
    )
    up.add_argument(
        "--force", action="store_true", help="re-download even if already cached"
    )
    up.set_defaults(func=_cmd_update)

    ix = sub.add_parser("index", help="prepare a saved native reference index and epitope/pMHC classes")
    ix.add_argument("--vdjdb", help="custom reference table, archive or directory; otherwise fetch VDJdb")
    ix.add_argument("--asset", default="default", choices=["slim", "full", "default", "primary", "legacy", "airr"])
    ix.add_argument("--species", default=None, help="optional reference species filter")
    ix.add_argument("--threads", type=int, default=0, help="native indexing threads (0 = automatic, all allocated physical cores)")
    ix.add_argument("--cache", default=None, help="reference download directory")
    ix.add_argument("--pin", default=None, help="pin a release when fetching VDJdb")
    ix.set_defaults(func=_cmd_index)

    m = sub.add_parser(
        "match",
        help="annotate sample(s) against VDJdb",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=_EXAMPLES,
    )
    m.add_argument("samples", nargs="+", help="AIRR rearrangement sample file(s) (TSV)")
    m.add_argument(
        "-o",
        "--output-prefix",
        default="vdjmatch_out",
        help="output path prefix; files are <prefix>.<sample>.{hits,calls,summary}.txt",
    )
    m.add_argument(
        "--reference", "--vdjdb", dest="vdjdb", default=None,
        help="custom reference path (default: fetch latest VDJdb release)"
    )
    m.add_argument("--reference-format", choices=["vdjdb", "labels"], default="vdjdb",
                   help="VDJdb-format reference or a simple labeled table (default: vdjdb)")
    m.add_argument("--locus", choices=["TRA", "TRB"], default=argparse.SUPPRESS,
                   help="single-chain reference locus and hint for queries without a locus column")
    m.add_argument(
        "--asset",
        default="default",
        choices=["slim", "full", "default", "primary", "legacy", "airr"],
        help="bundle/table role (default: primary, historical long fallback)",
    )
    m.add_argument("--cache", default=None, help="reference download directory")
    m.add_argument(
        "--input-format",
        default="auto",
        choices=["auto", "airr", "legacy", "custom"],
        help="query sequence producer/convention; repertoire formats are detected by vdjtools",
    )
    m.add_argument(
        "--sequence-convention",
        default=None,
        choices=["junction"],
        help="explicitly declare anchor-inclusive sequence for ambiguous custom tables",
    )
    m.add_argument(
        "--paired", action="store_true", help="read linked TRA/TRB cell rows"
    )
    m.add_argument("--search-mode", choices=["fixed", "ball", "unified"], default="fixed",
                   help="fixed scope, five graded balls, or experimental background-mass component scoring")
    m.add_argument("--unified-distance", choices=["edit", "gapblock"], default=None,
                   help="experimental unified-mode component, evaluated at every query length")
    m.add_argument("--fresh-reference", action="store_true", help="build the reference index from raw input in memory; never read or write a prepared bundle")
    m.add_argument("--no-hit-table", action="store_true", help="omit the expanded observation hit export; retain candidate and call tables")
    m.add_argument("--link", default=None, help="cell linkage column for --paired")
    m.add_argument('--epitope-profiles', action='store_true',
        help='with --fresh-reference: pool MHC by epitope with its modal annotation; keep all valid tail labels')
    m.add_argument(
        "--pin", default=None, help="pin a specific VDJdb release tag (default: latest)"
    )
    m.add_argument(
        "--config",
        default=None,
        help="JSON params file (see Params); explicit CLI flags below override its values",
    )
    m.add_argument(
        "-v",
        "--verbose",
        action="store_true",
        help="show native search stages and print per-sample time / queries-per-s / peak RSS",
    )
    for selector in (
        "epitope",
        "mhc_a",
        "mhc_b",
        "reference_id",
        "exclude_reference_ids",
        "evidence_type",
    ):
        m.add_argument(
            "--" + selector.replace("_", "-"),
            action="append",
            help="reference selector (repeatable)",
        )
    m.add_argument(
        "--mhc-match", choices=["exact", "compatible"], default="exact",
        help="reference restriction matching at exact or compatible family/allele resolution",
    )
    m.add_argument(
        "--control-species",
        choices=["human", "mouse"],
        help="background organism; required with --species any and calibration",
    )
    m.add_argument('--paired-marginals',action='store_true',
                   help='opt-in paired scope/ball axes and linked-first marginal fallback; final selection is uncalibrated')
    m.add_argument('--max-radius',type=int,choices=range(1,6),default=5,
                   help='ball mode: maximum total substitutions/insertions/deletions per chain (default: 5)')
    m.add_argument("--control", action="append", metavar="LOCUS=TABLE",
                   help="fresh raw junction control per active locus (repeatable)")
    m.add_argument("--fresh-control", action="store_true",
                   help="build fresh raw controls; human TRB bundled, other loci require --control")
    m.add_argument("--exclude-exact", action="store_true",
                   help="opt-in evaluation/record-reliability mode; ordinary queries retain exact hits")
    # --- params (overridable from --config; SUPPRESS default => only override JSON when passed) ---
    m.add_argument(
        "--species",
        default=argparse.SUPPRESS,
        help="species filter (default: HomoSapiens); any omits reference filtering",
    )
    m.add_argument(
        "--scope",
        default=argparse.SUPPRESS,
        help="search budget as substitutions,insertions,deletions,total-edits (default: 1,0,0,1)",
    )
    m.add_argument(
        "--matrix",
        default=argparse.SUPPRESS,
        choices=["vdjam", "none"],
        help="substitution matrix: vdjam (TCR-specific, bundled) or none (unit edit cost)",
    )
    m.add_argument(
        "--min-score",
        dest="min_score",
        type=int,
        default=argparse.SUPPRESS,
        help="minimum VDJdb confidence score (default: 0)",
    )
    m.add_argument(
        "--match-v",
        dest="match_v",
        action="store_const",
        const=True,
        default=argparse.SUPPRESS,
        help="require the V gene to match as well as the CDR3",
    )
    m.add_argument(
        "--match-j",
        dest="match_j",
        action="store_const",
        const=True,
        default=argparse.SUPPRESS,
        help="require the J gene to match as well as the CDR3",
    )
    calibration = m.add_mutually_exclusive_group()
    calibration.add_argument("--evalue", dest="evalue", action="store_const", const=True,
                             default=argparse.SUPPRESS, help="request control-calibrated E-values (opt-in for labeled references)")
    calibration.add_argument(
        "--no-evalue",
        dest="evalue",
        action="store_const",
        const=False,
        default=argparse.SUPPRESS,
        help="skip the control-calibrated E-value",
    )
    m.add_argument(
        "--no-align",
        dest="align",
        action="store_const",
        const=False,
        default=argparse.SUPPRESS,
        help="skip the per-hit CIGAR/alignment output",
    )
    m.add_argument(
        "--threads",
        type=int,
        default=argparse.SUPPRESS,
        help="native search threads (default: 0 = automatic, all allocated physical cores)",
    )
    m.set_defaults(func=_cmd_match)

    pc = sub.add_parser(
        "precursor",
        help="precursor frequency + unseen diversity for a TCR set",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=_PRECURSOR_EPILOG,
    )
    pc.add_argument(
        "samples", nargs="*", help="TCR table(s) (TSV/CSV); omit with --vdjdb"
    )
    pc.add_argument(
        "--vdjdb", action="store_true", help="score VDJdb itself instead of a file"
    )
    pc.add_argument(
        "--table", default=None, help="custom VDJdb table path (default: fetch latest)"
    )
    pc.add_argument("--pin", default=None, help="pin a specific VDJdb release tag")
    pc.add_argument(
        "--species", default="HomoSapiens", help="VDJdb species (default: HomoSapiens)"
    )
    pc.add_argument(
        "--mhc-class",
        dest="mhc_class",
        default=None,
        choices=["MHCI", "MHCII"],
        help="restrict VDJdb to one MHC class",
    )
    pc.add_argument(
        "-o", "--output", default="vdjmatch_precursor.txt", help="output TSV path"
    )
    # --- input columns ---
    pc.add_argument(
        "--junction-col",
        dest="junction_col",
        default="cdr3",
        help="junction column (Cys104..Phe/Trp118 inclusive; default: cdr3)",
    )
    pc.add_argument(
        "--group-by",
        dest="group_by",
        default=None,
        help="column to group by, one row of output per group (e.g. epitope)",
    )
    pc.add_argument(
        "--chain-col",
        dest="chain_col",
        default=None,
        help="locus column; each chain is scored with its own model",
    )
    pc.add_argument(
        "--capture-col",
        dest="capture_col",
        default=None,
        help="capture-unit column for the unseen-species fields (e.g. reference_id)",
    )
    pc.add_argument(
        "--no-unseen",
        dest="no_unseen",
        action="store_true",
        help="skip the Horvitz-Thompson unseen-species estimate",
    )
    # --- model + estimator ---
    pc.add_argument(
        "--locus", default="TRB", help="model locus when --chain-col is absent"
    )
    pc.add_argument(
        "--source", default="olga", help="recombination model set (default: olga)"
    )
    pc.add_argument(
        "--organism", default="human", help="model organism (mouse: --source arda)"
    )
    pc.add_argument(
        "-r",
        "--radius",
        type=int,
        default=1,
        help="neighbourhood radius in substitutions (default: 1, part of the estimator)",
    )
    pc.add_argument(
        "--alpha",
        type=float,
        default=0.1,
        help="cognacy retention per edit (default: 0.1, Mayer & Callan 2023)",
    )
    pc.add_argument(
        "--q",
        type=float,
        default=1.0,
        help="selection constant; 1 = uncalibrated raw mass (ALICE's TRB value: 9.41)",
    )
    pc.add_argument(
        "--min-junctions",
        dest="min_junctions",
        type=int,
        default=1,
        help="skip groups with fewer distinct junctions",
    )
    # --- absolute numbers ---
    pc.add_argument(
        "--n-cells",
        dest="n_cells",
        type=float,
        default=1e11,
        help="total T cells, for the expected precursor count (default: 1e11)",
    )
    pc.add_argument(
        "--compartment",
        type=float,
        default=1.0,
        help="fraction of the pool the restriction addresses (e.g. 0.3 for CD8)",
    )
    pc.add_argument(
        "--n-eff",
        dest="n_eff",
        type=float,
        default=None,
        help="independent rearrangements, for P(>=k precursors) and the seen/unseen "
        "clonotype counts",
    )
    pc.add_argument(
        "--selection",
        default="1.0",
        help="depth selection factor for the occupancy counts: a float, or 'auto' for "
        "the measured per-chain values (TRB 4.62, TRA 1.07)",
    )
    pc.add_argument(
        "--threads", type=int, default=0, help="worker threads (0 = automatic, all allocated physical cores)"
    )
    pc.add_argument(
        "-v", "--verbose", action="store_true", help="per-group progress bar"
    )
    pc.set_defaults(func=_cmd_precursor)

    from .first_hit import register

    register(sub)
    from .database import register as register_database
    register_database(sub)
    from .search import register as register_search

    register_search(sub)
    from .neighbours import register as register_neighbours
    evidence = register_neighbours(sub, name="evidence")
    annotation = register_neighbours(sub,name="annotate")
    # Reuse annotation's model without changing the calibrated scorer source.
    evidence.set_defaults(**annotation._defaults)
    evidence.description = "VDJmatch neighbourhood evidence for single or paired receptors."
    for choice in sub._choices_actions:
        if choice.dest == "evidence":
            choice.help = "VDJmatch neighbourhood evidence"
        elif choice.dest == "neighbours":
            choice.help = "legacy command; use evidence for the current model"
    for action in annotation._actions:
        if action.dest == "sample":
            action.nargs = "?"
            action.help = "junction table or directory of tables"
        elif action.dest in {"vdjdb", "locus", "output_prefix"}:
            action.required = False
            action.default = {"vdjdb": None, "locus": "auto", "output_prefix": "annotation"}[action.dest]
            if action.dest == "locus":
                action.choices = ["auto", "TRA", "TRB", "paired"]
            elif action.dest == "output_prefix":
                action.option_strings.append("-o")
                annotation._option_string_actions["-o"] = action
    annotation.add_argument("--metadata", help="TSV with path and optional sample_id; paths relative to this TSV")
    annotation.add_argument("--score-model", choices=("auto", "vdjmatch", "kernel"), default="auto",
                            help="auto uses VDJmatch for ordinary human and mouse annotation")
    annotation.add_argument("--score-null-dir", type=Path, action="append",
                            help="matched score null directory for each primary locus (TRA, TRB or paired)")
    annotation.add_argument("--score-tie-policy", choices=("abstain", "literal"),
                            help="paired VDJmatch tie policy (default: use the matched bank, otherwise abstain)")
    annotation.add_argument("--details", dest="selection_only", action="store_false",
                            help="use the kernel workflow and export per-target evidence and candidates")
    annotation.add_argument('--mock-replicates', type=int, default=200,
                            help='with --control: fresh draws per direction (default: 200)')
    annotation.add_argument('--seed', type=int, default=0, help='with --control: reproducible randomization seed')
    annotation.add_argument('--fpr', type=float, default=.01,
                            help='any-call false-positive rate with --control or --score-null-dir (default: 0.01)')
    annotation.add_argument('--evidence-type', action='append', help='with --control: filter reference evidence before recalibration')
    annotation.add_argument('--min-score', type=int, default=0, help='with --control: minimum reference evidence score')
    annotation._option_string_actions['--control'].help = 'one raw control repertoire; calibrate the complete combined score on demand'
    basic = {'help', 'vdjdb', 'locus', 'species', 'reference_population', 'epitope', 'mhc_a', 'mhc_b',
             'mhc_match', 'threads', 'verbose', 'control', 'exclude_exact', 'output_prefix', 'metadata',
             'mock_replicates', 'seed', 'fpr', 'evidence_type', 'min_score', 'score_model', 'score_null_dir', 'score_tie_policy'}
    advanced = annotation.add_argument_group('Advanced scorer diagnostics')
    for action in list(annotation._optionals._group_actions):
        if action.dest not in basic:
            annotation._optionals._group_actions.remove(action)
            advanced._group_actions.append(action)
    annotation.set_defaults(func=_cmd_annotate, selection_only=True)
    from .dist import register as register_dist
    register_dist(sub)
    from .cohort import register as register_cohort
    register_cohort(sub)
    from .cluster import register as register_cluster
    register_cluster(sub)
    from .evalue import register as register_evalue
    register_evalue(sub)
    from .matrix_scale import register as register_matrix_scale
    register_matrix_scale(sub)
    from .pgen import register as register_pgen
    register_pgen(sub)
    from .calibration import register as register_calibration
    register_calibration(sub)
    from .ordered_calls import register as register_ordered_calls
    register_ordered_calls(sub)
    from .reference_calls import register as register_reference_calls
    register_reference_calls(sub)
    from .reference_confusion import register as register_reference_confusion
    register_reference_confusion(sub)
    from .reference_profiles import register as register_reference_profiles
    register_reference_profiles(sub)
    from .reference_rule_scores import register as register_reference_rule_scores
    register_reference_rule_scores(sub)
    from .paired_labels import register as register_paired_labels
    register_paired_labels(sub)
    from .paired_score import register as register_paired_score
    register_paired_score(sub)
    from .paired_order import register as register_paired_order
    register_paired_order(sub)
    from .graph_noise import register as register_graph_noise
    register_graph_noise(sub)
    from .radius import register as register_radius
    register_radius(sub)
    from .support import register as register_support
    register_support(sub)
    from .structure import register as register_structure
    register_structure(sub)
    from .coverage import register as register_coverage
    register_coverage(sub)
    from .diagnostics import register as register_diagnostics
    register_diagnostics(sub)
    from .control_model import register as register_control_model
    register_control_model(sub)
    from .competitive import register as register_competitive
    register_competitive(sub)
    from .score import register as register_score
    register_score(sub)
    from .blast import register as register_blast
    register_blast(sub)
    from .background import register as register_background
    register_background(sub)
    from .reference_pairing import register as register_reference_pairing
    register_reference_pairing(sub)
    from .reference_density import register as register_reference_density
    register_reference_density(sub)
    from .bet import register as register_bet
    register_bet(sub)
    from .repertoire_tcrnet import register as register_repertoire_tcrnet
    register_repertoire_tcrnet(sub)
    from .repertoire_exact import register as register_repertoire_exact
    register_repertoire_exact(sub)
    from .repertoire_report import register as register_repertoire_report
    register_repertoire_report(sub)

    return p


def subcommands() -> dict[str, str]:
    """Every registered subcommand, aliases included, mapped to its one-line help.

    An alias shares its parser with the canonical name and carries no help entry
    of its own, so it is invisible in the ``--help`` listing. It is still a name
    a user can type, so it belongs in the inventory.
    """
    actions = [action for action in build_parser()._subparsers._group_actions
               if isinstance(action, argparse._SubParsersAction)]
    helps = {choice.dest: choice.help or "" for action in actions for choice in action._choices_actions}
    canonical: dict[int, str] = {}
    for action in actions:
        for name, parser in action.choices.items():
            canonical.setdefault(id(parser), name)
    return {name: helps.get(canonical[id(parser)], "")
            for action in actions for name, parser in action.choices.items()}


def main(argv: list[str] | None = None) -> int:
    p = build_parser()

    import os

    # Argument conversion may initialize vdjtools. Preserve caller settings first.
    previous_threads = os.environ.get("POLARS_MAX_THREADS")
    kernel_env = ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS")
    original_kernels = {key: os.environ.get(key) for key in kernel_env}
    a = p.parse_args(argv)
    native_threads = None
    evidence_commands = {"database-evidence"}
    evidence_commands.add('paired-score')
    evidence_commands.update({'score', 'score', 'mouse-paired-rank'})
    evidence_commands.add('repertoire-exact')
    evidence_commands.add('graph-noise')
    evidence_commands.update({'reference-diagnostics', 'reference-profiles', 'reference-rule-scores', 'prepare-control', 'reference-density', 'score-policy', 'score-confusion', 'paired-labels', 'motif-position', 'index', 'update', 'bet', 'repertoire-tcrnet'})
    if a.cmd == 'annotate' and a.control and a.background == 'vdjdb-other':
        evidence_commands.add('annotate')
    previous_kernels = original_kernels if a.cmd in evidence_commands else {}
    if a.cmd in {"match", "update", "first-hit", "database-evidence", "search", "historical-density", "neighbours", "evidence", "annotate", "scoring-audit", "pgen", "reference-calls", "paired-evidence-order", "reference-radius", "reference-support", "reference-structure", "reference-coverage", "fixed-scope", "trained-score"} | evidence_commands:
        import os
        import json

        threads = getattr(a, "threads", 0)
        if getattr(a, "config", None) and not hasattr(a, "threads"):
            threads = json.loads(Path(a.config).read_text()).get("threads", 0)
        if isinstance(threads, bool) or not isinstance(threads, int) or threads < 0:
            p.error("threads must be a nonnegative integer")
        from vdjtools.cores import kernel_threads
        try:
            threads = kernel_threads(threads)
        except (TypeError, ValueError) as exc:
            p.error(str(exc))
        a.threads = native_threads = threads
        if threads > 0:
            try:
                table_threads = int(previous_threads) if previous_threads is not None else threads
            except ValueError:
                p.error("POLARS_MAX_THREADS must be a positive integer")
            if table_threads < 1:
                p.error("POLARS_MAX_THREADS must be a positive integer")
            if (a.cmd == 'database-evidence' or
                    (a.cmd == 'bet' and a.null != 'reference') or
                    (a.cmd == 'annotate' and a.cmd in evidence_commands)):
                table_threads = 1
            os.environ["POLARS_MAX_THREADS"] = str(min(threads, table_threads))
    os.environ.update(dict.fromkeys(previous_kernels, "1"))
    try:
        if native_threads is not None and "polars" in sys.modules:
            import polars as pl
            if pl.thread_pool_size() > native_threads:
                raise ValueError("initialized Polars pool exceeds threads; start a fresh process with POLARS_MAX_THREADS set to the requested budget")
        return a.func(a)
    except (ValueError, FileNotFoundError, RuntimeError) as exc:
        p.error(str(exc))
    finally:
        if previous_threads is None:
            os.environ.pop("POLARS_MAX_THREADS", None)
        else:
            os.environ["POLARS_MAX_THREADS"] = previous_threads
        for key, value in previous_kernels.items():
            if value is None:
                os.environ.pop(key, None)
            else:
                os.environ[key] = value


if __name__ == "__main__":
    raise SystemExit(main())
