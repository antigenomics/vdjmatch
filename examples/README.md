# Worked notebooks and CLI examples

Run from an isolated installation with `vdjmatch` on PATH. Two of the seven Jupyter lessons use published receptor panels. The other five use synthetic queries or report tables. The first three lessons require an official VDJdb release.

Browse the [examples gallery](https://docs.isalgo.dev/vdjmatch/examples.html) and
[notebooks gallery](https://docs.isalgo.dev/vdjmatch/notebooks.html).

| Workflow | Read online | Notebook source | Shell script |
| --- | --- | --- | --- |
| Human TRB gene usage and junction lengths | [Preview](https://docs.isalgo.dev/vdjmatch/notebooks/gene_usage.html) | [gene_usage.ipynb](gene_usage.ipynb) | Python with VDJtools |
| Paired mouse receptor neighborhoods | [Preview](https://docs.isalgo.dev/vdjmatch/notebooks/paired_neighbors.html) | [paired_neighbors.ipynb](paired_neighbors.ipynb) | `vdjmatch dist` and `vdjmatch summarize` |
| Official VDJdb annotation | [Preview](https://docs.isalgo.dev/vdjmatch/notebooks/vdjdb_annotation.html) | [vdjdb_annotation.ipynb](vdjdb_annotation.ipynb) | `vdjmatch annotate` |
| Custom complete pMHC and opaque labels | [Preview](https://docs.isalgo.dev/vdjmatch/notebooks/annotation.html) | [annotation.ipynb](annotation.ipynb) | [annotate.sh](annotate.sh) |
| Exact-hit policy | [Preview](https://docs.isalgo.dev/vdjmatch/notebooks/comparison.html) | [comparison.ipynb](comparison.ipynb) | [compare.sh](compare.sh) |
| Receptor neighbourhoods | [Preview](https://docs.isalgo.dev/vdjmatch/notebooks/clustering.html) | [clustering.ipynb](clustering.ipynb) | `vdjmatch dist` and `vdjmatch cluster` |
| Repertoire enrichment report | [Preview](https://docs.isalgo.dev/vdjmatch/notebooks/repertoire_evidence.html) | [repertoire_evidence.ipynb](repertoire_evidence.ipynb) | [repertoire_report.sh](repertoire_report.sh) |

```sh
sh examples/annotate.sh NEW_ANNOTATION_DIRECTORY
sh examples/compare.sh NEW_COMPARISON_DIRECTORY
sh examples/database.sh NEW_DATABASE_DIRECTORY
# Use an existing VDJdb primary build without downloading or rebuilding it:
sh examples/annotate.sh NEW_BUILD_DIRECTORY /path/to/build/tables/vdjdb.parquet
```

Keep the complete directory together. The shell scripts use four native
threads and require a fresh output directory. The optional second argument to
`annotate.sh` supplies a local reference table or archive. VDJdb AIRR bundles
must provide receptor species for species-filtered annotation.

Ordinary annotation uses VDJmatch on supported human and mouse lanes and retains
exact junction hits. The three VDJdb notebooks use the default reference
fetch. Set `VDJMATCH_EXAMPLE_VDJDB` to an official release ZIP for an offline
run. The saved output uses the [6 November 2026 archive](https://github.com/antigenomics/vdjdb-db/releases/download/2026-11-06/vdjdb-legacy-2026-11-06.zip). The custom-reference notebook checks a four-row AIRR cohort and two wide
pairs, including a missing beta chain. It also demonstrates direct lookup for
opaque labels via `Annotator.from_labels`. The exact-hit policy notebook
compares the two search policies using the same VDJmatch score and fixed reference.
Open notebooks from the repository root or the complete examples directory.

The CLI records the scorer, reference identity and hit-list policy in its
manifest. The supplied workflows display descriptive scores. To report
empirical E-values, supply a VDJmatch null bank that matches the official release
ZIP and the complete search policy.

`database.sh` checks three synthetic queries against the same offline reference
and one supplied synthetic raw control. Exact/one-edit/no-hit queries return
`p_both` values 1.0/1.0/1.0; exact presence is a separate boolean. These
small fixtures explain the calculation, not a biological null law.

The bundled queries and custom reference are deterministic software fixtures. `DEMO_A`/`DEMO_B` are demonstration labels,
not experimental binding truth. Literal junctions include conserved anchors.
There is no RNG or fit and no accuracy or calibration claim.

Offline reference SHA256: `3ed6c1baafe2ec51bac658a02fa806d4a866ffcffc1ff7e1a391188050bcb76d`.
The Git version of this directory pins the raw inputs; CLI manifests record the
reference and scoring configuration of each fresh invocation.

## Verify the gallery against this checkout

From the repository root, install the matching source in an isolated environment
and run the offline shell workflows and four offline notebooks:

```sh
uv venv .venv-gallery
uv pip install --python .venv-gallery/bin/python -r examples/requirements-notebooks.txt
.venv-gallery/bin/python examples/check_gallery.py NEW_GALLERY_OUTPUT_DIRECTORY
```

The checker creates a kernel for that interpreter, saves executed notebooks
with cell timings in the new output directory and exits nonzero on failure.
Use the same Git checkout for source, scripts and documentation. Released
packages need the examples from their matching release tag.
The default check needs no downloads. Add `--vdjdb-reference /path/to/release.zip`
to execute all three VDJdb lessons. Add `--scientific` to
include the biological notebooks and the interactive compendium export, which
need their documented inputs and may download public data. Shell examples
have a 120-second limit. Ordinary notebook cells and the compendium export
have a 300-second limit. The deferred full-cohort vaccination cell has a
1,800-second limit.

## Biological examples

The [historical kernel diagnostic](../bench/accuracy.ipynb) illustrates metric construction on the
supplied panels. The recorded figures describe that scorer and population.
The separate historical three-score comparison can be reproduced from the
terminal:

```sh
python examples/accuracy.py --benchmark /path/to/airr_benchmark \
  --reference reference.zip --germline-background raw-prior.airr.tsv \
  --sorted-input original-sorted.tsv --threads 4 --output accuracy-run
```

The optional sorted input preserves original LLW/LLL labels and V/J calls.
Without it, the contrast uses explicitly labelled mirror gene calls. The raw
germline background supplies original scoring's junction/V/J prior population.
Outputs include all three source-row scores, exact counts, ROC-AUC/AP, individual
opposite-class rank losses, TP/FP trajectories, figures and per-stage resources.
The complete mirror control tasks remain separate from the sorted contrast.

| Notebook | Raw inputs | Figures |
| --- | --- | --- |
| [vaccination.ipynb](vaccination.ipynb) | All local `airr_yfv19` repertoires and metadata | LLW evidence ranks, complete read coverage and neighbourhood support |
| [precursor_estimates.ipynb](precursor_estimates.ipynb) | Complete TRB sets for GIL, NLV and LLW | Model frequency, expected cells, occupancy |

Set `AIRR_BENCHMARK` to the complete benchmark mirror (default
`~/hf/airr_benchmark`) and `AIRR_YFV19` to the vaccination data directory
(default `~/hf/airr_yfv19`). The vaccination runner reads every local AIRR
repertoire named in `metadata.txt`, preserving donors, days and technical
replicates. All donors have the author-declared A*02 restriction. It scores every
eligible TRB V/junction/J key in one batch and restores complete replicate read
counts. Original sample identifiers and mappings stay private. No biological
inputs are copied into this repository.
The producer's full ``junction_aa`` is retained whenever its amino acids are
valid; noncanonical anchor residues are flagged rather than discarded.
The inputs do not report receptor functionality.

```sh
python examples/vaccination.py --dataset /path/to/airr_yfv19 \
  --reference reference.zip --threads 4 --memory-gb 24 --output vaccination-run
```

`coverage.tsv` records retained/dropped rows and read denominators;
`observations.tsv` preserves replicate counts, LLW scores and query dispositions.
`support.tsv` counts radius and exact-junction support. The evidence-ranked
coverage curves use complete score-tied groups; no abundance cutoff or binding
threshold is fitted. The CLI has a 30-minute timeout and a sampled RAM ceiling
(24 decimal GB by default, at most 32 GB).

The notebooks use the installed CLI for every core calculation, one native
batch per population, four native threads and one-thread numerical helper pools.
Their final tables are regenerated in a new temporary directory on every run.
`profile_cli.py` measures whole-CLI elapsed time, sampled process-tree RSS, CPU
seconds and live threads; install the `bench` extra for its existing `psutil`
dependency. On macOS, process inspection requires an ordinary terminal/kernel
with permission to inspect its own processes. A restricted sandbox may reject it.
See the [resource measurements](https://docs.isalgo.dev/vdjmatch/performance.html).

The precursor notebook retains reviewed aggregate outputs. The
full-cohort vaccination notebook is a workflow draft with no completed cohort
outputs. The recorded four-worker attempt used an earlier canonical-residue
subset and exceeded 30 minutes; it does not measure the current complete-cohort
runner. See the [recorded timing scope](../docs/performance.rst). To execute
the biological workflows alongside the original gallery in a fresh environment:

```sh
.venv-gallery/bin/python examples/check_gallery.py NEW_OUTPUT_DIRECTORY --scientific
```

Use a new directory for each verification. The checker records cell timing and
keeps complete execution outputs private; docs builds never execute notebooks.


## Read the biological examples in the right order

1. Run `vdjdb_annotation.ipynb` with an official reference, or use
   `annotation.ipynb` to learn query identities, complete pMHC keys and no-hit
   outputs on a small synthetic reference.
2. Run `comparison.ipynb` to inspect how exact-hit exclusion affects VDJmatch
   evidence on identical queries with the same reference.
3. Read `vaccination.ipynb` as an annotation/coverage example. Its neighbourhood
   evidence is distinct from the manuscript's mock-reference enrichment test.
4. Use the [repertoire method guide](../docs/repertoire-method.rst) to select
   the null, matching/V/J rule, counting unit and aggregation before interpreting
   repertoire outputs. Do not transfer a selected bulk radius to paired exposure
   solely because both workflows use the same sequences or matrix.

For manuscript reporting notebooks, consume the authoritative final CLI tables
with their manifests. Replotting does not authorize rescoring. Inspect chain
P-values beside nominal/BH families; show paired/union support without statistical
borders. Keep all timepoints and separate technical libraries from donors.

For completed repertoire enrichment, `repertoire_report.sh COUNTS SUMMARY PREFIX`
uses the shipping `repertoire-report` CLI to show all 200 mocks and the recorded
empirical P and BH q values. Its default `curve_mean` endpoint is full-data mean
discoverable matched clonotype richness over whole-library sampling effort.
Generate this endpoint with `repertoire-exact --pgen-features FEATURES --abundance-metrics`;
the supplied verified marginal probabilities are binned directly, without Q or
V/J probability correction. Supply `records` as a fourth argument for raw source-clonotype counts.
Use final tables produced under the same model, reference and null law. Private
YF/COVID tables and identifiers are intentionally not bundled with this example.

Run [repertoire_evidence.ipynb](repertoire_evidence.ipynb) for an offline
synthetic final-table reporting lesson. It invokes the same CLI, verifies that
recorded P/q values survive rendering and displays every mock endpoint.
