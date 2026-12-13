<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="assets/vdjmatch_dark.svg">
    <source media="(prefers-color-scheme: light)" srcset="assets/vdjmatch_light.svg">
    <img alt="VDJmatch" src="https://raw.githubusercontent.com/antigenomics/vdjmatch/master/assets/vdjmatch_light.png" width="340">
  </picture>
</p>

<h1 align="center">vdjmatch — TCR peptide–MHC annotation</h1>

<p align="center">
  <a href="https://pypi.org/project/vdjmatch/"><img alt="PyPI" src="https://img.shields.io/pypi/v/vdjmatch"></a>
  <a href="https://github.com/antigenomics/vdjmatch/actions/workflows/tests.yml"><img alt="tests" src="https://github.com/antigenomics/vdjmatch/actions/workflows/tests.yml/badge.svg"></a>
  <a href="https://docs.isalgo.dev/vdjmatch/"><img alt="docs" src="https://github.com/antigenomics/vdjmatch/actions/workflows/docs.yml/badge.svg"></a>
  <img alt="python" src="https://img.shields.io/badge/python-3.10%2B-blue">
  <a href="https://github.com/antigenomics/vdjmatch/blob/master/LICENSE"><img alt="license" src="https://img.shields.io/badge/license-Academic%20%26%20Non--Commercial-green"></a>
</p>

<p align="center"><b>
  <a href="https://docs.isalgo.dev/vdjmatch/tutorial.html">Get started</a> ·
  <a href="https://docs.isalgo.dev/vdjmatch/how-to.html">Guides</a> ·
  <a href="https://docs.isalgo.dev/vdjmatch/reproducing.html">Paper replay</a> ·
  <a href="https://docs.isalgo.dev/vdjmatch/cli.html">Commands</a> ·
  <a href="https://docs.isalgo.dev/vdjmatch/api.html">API</a> ·
  <a href="https://docs.isalgo.dev/vdjmatch/examples.html">Examples</a>
</b></p>

`vdjmatch` ranks peptide–MHC evidence for human and mouse T-cell receptors
against VDJdb or a compatible reference. The VDJmatch score combines weighted
junction and V-region distances with evidence from nearby references and competing
targets. It supports TRA, TRB and paired-chain receptors and preserves unsupported
queries and ambiguous rankings.
[VDJdb](https://github.com/antigenomics/vdjdb-db) · [Score and calibration](https://docs.isalgo.dev/vdjmatch/score-formalism.html)

## Quick start

```sh
python -m pip install vdjmatch
vdjmatch annotate sample.tsv -o annotation
```

To upgrade an existing installation, run `python -m pip install --upgrade vdjmatch`.
See the [release notes](https://docs.isalgo.dev/vdjmatch/releases.html) for
changes to scoring and calibration.

Native Windows is supported without WSL using the same pip installation.
Source builds of the native dependencies require Microsoft C++ Build Tools.
Windows CI builds the source stack and checks single-chain, paired and CLI
annotation on synthetic fixtures.

Supply a table or directory of tables with `junction_aa` (including the conserved
C and terminal F/W), `v_call` and `locus` (TRA or TRB). For linked pairs put
`junction_aa_alpha`, `junction_aa_beta`, `v_call_alpha` and `v_call_beta` on one row.
The first run downloads the pinned VDJdb release. Use `--vdjdb reference.zip`
or `--vdjdb reference.tsv` to supply a local reference.

Read **`annotation.selection.tsv`**. The winner combines `selected_epitope`,
`selected_mhc_a`, `selected_mhc_b` and `selected_mhc_class`. Larger `score`
means stronger inverse-rank evidence. A unique winner has `selection_status`
of `ranked_evidence`. Ties produce one `ambiguous` row per tied target.
Only a matching `--score-null-dir` bank supplies empirical calibration.
The `--evalue` switch belongs to the separate `match` search.

Supply the V allele when known. A bare gene uses `*01` when available.
An unavailable allele falls back to a template of the same gene. If the gene
is absent, provide the locus so ARDA can propose V templates from the junction.
Check `annotation.queries.tsv` for fallback flags and proposal counts. Multiple
proposals indicate ambiguity.

The selection table stops at the winning rank. Use `score` for the full
target matrix. The old `--top-k` option has been removed.

```sh
vdjmatch score queries.tsv --vdjdb reference.zip --species human --locus TRB --output-dir scores
```

Read `scores/base.npz` with `queries.tsv` and `targets.tsv` for its axes,
and `maxima.tsv` for winners.
Ordinary annotation retains exact hits. The [assay table](https://docs.isalgo.dev/vdjmatch/tutorial.html#assay-score-workflow)
gives commands and hit masks for TCRvdb CD69, measured NLV and ELA/LLL/LLW. Analysis scripts compute precision–recall and macro recall.

To restrict a reference before scoring, use e.g.
`vdjmatch annotate sample.tsv --mhc-a 'HLA-A*02' --mhc-match compatible -o a02`.
This changes the competitors. To keep full-catalogue scores, filter the selection
table afterwards. Use `--antigen-species` for the peptide source and `--species`
for the receptor organism. For human self antigens, use `--antigen-species HomoSapiens`.
Class I HLA-B belongs in `--mhc-a`. For class II, use `--mhc-b` for DRB
and supply both chains to specify a DQ or DP heterodimer.

Build a calibration bank from independent null queries with the same receptor
view, release ZIP, scoring rule and exact-hit policy.

```sh
vdjmatch score control.tsv --vdjdb reference.zip --species human --locus TRB --maxima-only --null-source control --output-dir trb-null
vdjmatch annotate sample.tsv --vdjdb reference.zip --species human --locus TRB --score-null-dir trb-null -o calibrated
```

For a small offline example, download the [examples directory](https://github.com/antigenomics/vdjmatch/tree/master/examples) and run
`sh examples/annotate.sh annotation-demo` from the repository root.

## Choose a command

Use `annotate` for peptide–MHC calls, `score` for per-target scores, `dist` for
receptor distances and `summarize` for coverage by sample. Use `match` for
fixed-scope sequence search. Its default `--soft-v` weights single-chain and
marginal evidence by aligned BLOSUM62 similarity. Use `--no-soft-v` to disable it.
In the default receptor distance, the junction uses VDJAM and the templated
V regions use BLOSUM62 scaled to the same maximum substitution cost of four
distance units before weighting. The `evidence`, `reference-*`, `repertoire-*`,
`bet` and calibration commands produce manuscript and repertoire-level outputs.
See the [command reference](https://docs.isalgo.dev/vdjmatch/cli.html).

## How much of each sample matches a panel?

The neighborhood commands require VDJmatch 1.8.0 or later. For human TRB,
give both tables a unique row `id`, `junction_aa` and `v_call`. In
`sample_rows.tsv`, also supply `sample_id` and the read count `reads` for each
receptor. This example keeps all pairs at distance zero.

```sh
vdjmatch dist panel.tsv --reference sample_rows.tsv --radius 0 \
  --id-col id --reference-id-col id --output links.tsv
vdjmatch summarize --edges links.tsv --queries panel.tsv --reference sample_rows.tsv \
  --id-col id --reference-id-col id --count-col reads --output coverage.tsv
```

In `coverage.tsv`, `matched_fraction` divides reads on selected rows by all
reads in that sample. A row selected by two panel receptors counts once.
Samples with no links remain visible. For a different question, find each
receptor's closest neighbors within one table using
`vdjmatch dist panel.tsv --exclude-self --nearest 1 --id-col id --output nearest.tsv`.
This keeps every tie and excludes only the query row itself.

The [worked example](https://docs.isalgo.dev/vdjmatch/distances.html)
creates both inputs and shows the Python equivalents `receptor_distances()`
and `summarize_neighborhoods()`. Coverage describes the supplied links.
Use the [paper replay guide](https://docs.isalgo.dev/vdjmatch/reproducing.html)
for assay scoring, clustering and repertoire enrichment.

## Algorithm overview

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="assets/algorithm-overview-dark.svg">
  <source media="(prefers-color-scheme: light)" srcset="assets/algorithm-overview.svg">
  <img alt="VDJmatch workflow and scoring. Receptor annotation uses pair-relative VDJAM and inverse-rank neighbourhood evidence. Repertoire enrichment compares a target reference panel with matched mock panels." src="https://raw.githubusercontent.com/antigenomics/vdjmatch/master/assets/algorithm-overview.png" width="100%">
</picture>

[Open the full-size workflow diagram](https://raw.githubusercontent.com/antigenomics/vdjmatch/master/assets/algorithm-overview.png)

## Is this sample positive?

A specificity database is a panel of biomarkers, and the question a clinic or a
trial asks of one is not which receptor resembles which entry, but whether *this
sample* carries the response. That is a different decision with a different
null: a 1% false-call rate over single generated receptors is not a 1% rate over
a sample holding thousands of them.

```sh
vdjmatch bet samples.tsv --null reference \
  --vdjdb reference.tsv.gz --control control.tsv.gz \
  --model-source isalgo --pgen-mismatches 1 --mock-policy pgen --mock-replicates 200 --seed 42 \
  --output-prefix calls
```

The target's reference panel is compared with mock panels matched to it on
generation probability and drawn from a healthy control repertoire, so the
sample is called when its match to the real panel exceeds its own mock panels.
Allow one mismatch when estimating that probability: the exact-junction
probability of one amino-acid junction is small enough that at realistic depth
the sequence is never expected to recur, so an exact histogram puts much of a
panel in strata no observed repertoire can populate. If the control already has
scored Hamming-one features, pass the feature file with `--pgen-features`.
[Matching, nulls and count units](https://docs.isalgo.dev/vdjmatch/repertoire-method.html)

## Choose a reference

Run annotation against a user-supplied VDJdb-format table with peptide–MHC labels and
receptor species, junctions and V genes. Set a common `complex_id` on both
chain rows of each genuine reference pair.

```sh
vdjmatch annotate queries.tsv --vdjdb reference.tsv -o custom
```

The command reports ranked evidence for a standalone custom table. Applying a
calibration null bank requires the same reference ZIP and scoring configuration used to
fit the bank.

Use `match` or `Annotator` for fixed-scope candidate matching and for
references with arbitrary labels.

- For the official VDJdb release, use `Annotator.latest()` in Python or
  `vdjmatch match queries.tsv` at the command line.
- For a local VDJdb-format table or archive, use
  `Annotator.from_path` with `"reference.tsv"` or run:

  ```sh
  vdjmatch match queries.tsv --reference reference.tsv
  ```

- For a labeled reference, use `Annotator.from_labels(rows, locus="TRB")`
  or run:

  ```sh
  vdjmatch match queries.tsv --reference labels.csv \
    --reference-format labels --locus TRB
  ```

`--vdjdb` remains an alias for `--reference`. Ordinary queries retain exact matches.
Use `--exclude-exact` only when explicitly evaluating a classifier or assessing
record reliability; it filters hits while retaining the complete reference model.

A simple single-chain reference needs `junction_aa,label` (or `epitope` instead of
`label`). Supply `--locus TRA/TRB` or a reference `locus` column. For paired tables,
use the columns `junction_aa_alpha`, `junction_aa_beta` and `label` and add
`--paired`. Each reference row links its actual TRA/TRB pair. V/J, species and MHC metadata are optional. Missing
query locus fields use the explicit hint or the reference's sole locus; supplied
query metadata is retained. The sequences include conserved junction anchors.

```python
from vdjmatch import Annotator

single = Annotator.from_labels([("CASSQYF", "class-a"), ("CATSRYF", "class-b")], locus="TRB")
calls = single.annotate(["CASSQYF", "CWWWWWWWF"])

paired = Annotator.from_labels([("CAVQYF", "CASSQYF", "class-a")])
```

Labeled references are indexed directly without VDJdb-specific curation or
reference-diagnostic preparation. Their labels are opaque class names, reported
in the existing `epitope` output fields. They default to uncalibrated matching;
request `--evalue` with the appropriate organism/controls for calibration.
Run [the synthetic single/paired example](https://github.com/antigenomics/vdjmatch/blob/master/examples/labeled_references.py) for a
complete Python example.

## Documentation

- Explore [16,424 human TRB records](https://docs.isalgo.dev/vdjmatch/notebooks/gene_usage.html) or [89 paired mouse receptors](https://docs.isalgo.dev/vdjmatch/notebooks/paired_neighbors.html) from VDJdb.
- Learn the workflow in [Getting started](https://docs.isalgo.dev/vdjmatch/tutorial.html) and the [rendered notebooks](https://docs.isalgo.dev/vdjmatch/notebooks.html).
- Annotate a cohort or use an offline reference with the [how-to guides](https://docs.isalgo.dev/vdjmatch/how-to.html) and [runnable examples](https://docs.isalgo.dev/vdjmatch/examples.html).
- Look up inputs, options and outputs in the [CLI reference](https://docs.isalgo.dev/vdjmatch/cli.html) and [Python API](https://docs.isalgo.dev/vdjmatch/api.html).
- Understand the [scoring formulas](https://docs.isalgo.dev/vdjmatch/scoring.html) and [evidence calibration](https://docs.isalgo.dev/vdjmatch/explanation.html).
- Test repertoire enrichment using [matching, nulls and count units](https://docs.isalgo.dev/vdjmatch/repertoire-method.html).
- Estimate precursor frequency with the [method guide](https://docs.isalgo.dev/vdjmatch/pgen.html) and [experimental compendium](https://docs.isalgo.dev/vdjmatch/compendium.html).

The legacy Java/Groovy implementation remains on [`legacy-java`](https://github.com/antigenomics/vdjmatch/tree/legacy-java)
and [Java tag 1.3.1](https://github.com/antigenomics/vdjmatch/tree/1.3.1), with
JitPack artifact `com.github.antigenomics:vdjmatch:1.3.1`.

## Repository layout

- `src/vdjmatch/` contains the Python package. `cli/` defines
  commands, `runner/` coordinates annotation and scoring, `match/` owns receptor
  search and distance, `cluster/` owns clustering and overlap, and `replay/`
  contains historical implementations used to reproduce earlier analyses.
- `docs/`, `examples/`, and `assets/` hold the user
  guides, runnable examples, and README artwork.
- `scripts/` builds package inputs, `bench/` holds benchmark
  tooling, and `tests/` checks the package.

## CPU budgets

`threads=0` selects the available physical cores, constrained by CPU affinity,
scheduler allocation and container quota. On a fully allocated 20-core/40-thread
host, automatic selection uses 20 workers. Use `1` for serial work; an explicit
positive count may use logical CPUs within the allocation.

Sample workers keep their inner numerical kernels serial.

## License

ISALGO LAB Academic and Non-Commercial Research License v1.0. See [LICENSE](https://github.com/antigenomics/vdjmatch/blob/master/LICENSE).
