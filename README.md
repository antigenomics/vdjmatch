<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="assets/vdjmatch_dark.svg">
    <source media="(prefers-color-scheme: light)" srcset="assets/vdjmatch_light.svg">
    <!-- Absolute PNG fallback: PyPI strips <picture>/<source> and cannot render a relative or
         raw-served SVG, so the logo must be an absolute-URL raster here. GitHub uses the SVG sources.
         Use the light (dark-on-transparent) raster so it reads on PyPI's white page. -->
    <img alt="vdjmatch" src="https://raw.githubusercontent.com/antigenomics/vdjmatch/master/assets/vdjmatch_light.png" width="340">
  </picture>
</p>

<h1 align="center">vdjmatch — TCR peptide–MHC annotation</h1>

<p align="center">
  <a href="https://pypi.org/project/vdjmatch/"><img alt="PyPI" src="https://img.shields.io/pypi/v/vdjmatch"></a>
  <a href="https://github.com/antigenomics/vdjmatch/actions/workflows/tests.yml"><img alt="tests" src="https://github.com/antigenomics/vdjmatch/actions/workflows/tests.yml/badge.svg"></a>
  <a href="https://docs.isalgo.dev/vdjmatch/"><img alt="docs" src="https://github.com/antigenomics/vdjmatch/actions/workflows/docs.yml/badge.svg"></a>
  <img alt="python" src="https://img.shields.io/badge/python-3.10%2B-blue">
  <a href="LICENSE"><img alt="license" src="https://img.shields.io/badge/license-Academic%20%26%20Non--Commercial-green"></a>
</p>

<p align="center"><b>
  <a href="https://docs.isalgo.dev/vdjmatch/tutorial.html">Get started</a> ·
  <a href="https://docs.isalgo.dev/vdjmatch/how-to.html">Guides</a> ·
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

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="assets/algorithm-overview-dark.svg">
    <source media="(prefers-color-scheme: light)" srcset="assets/algorithm-overview.svg">
  <img alt="VDJmatch workflow: shared receptor-table validation and curated VDJdb search, followed by receptor annotation or matched-reference repertoire enrichment" src="https://raw.githubusercontent.com/antigenomics/vdjmatch/master/assets/algorithm-overview.png" width="100%">
  </picture>
</p>

## Quick start

```sh
python -m pip install vdjmatch
vdjmatch annotate sample.tsv -o annotation
```

Native Windows is supported without WSL using the same pip installation.
Source builds of the native dependencies require Microsoft C++ Build Tools.
Windows CI builds the source stack and checks single-chain, paired and CLI
annotation on synthetic fixtures.

Use AIRR `junction_aa` with conserved anchors, V calls and chain identities.
On first use the command fetches VDJdb and applies the curated reference policy.
Add `--vdjdb reference.zip` to pin a local release. The `*.selection.tsv` table
reports scores and ranking status. Supply matching `--score-null-dir` banks for
calibrated calls. Ordinary annotation retains exact hits.

For a small offline example, download the [examples directory](examples/) and run
`sh examples/annotate.sh annotation-demo` from the repository root.

## Choose a command

Use `annotate` for peptide–MHC calls, `score` for per-target scores, and
`dist` for receptor distances under the same geometry. Use `match` for
fixed-scope sequence search. The `evidence`, `reference-*`, `repertoire-*`,
`bet` and calibration commands produce manuscript and repertoire-level outputs.
See the [command reference](https://docs.isalgo.dev/vdjmatch/cli.html).

## Is this sample positive?

A specificity database is a panel of biomarkers, and the question a clinic or a
trial asks of one is not which receptor resembles which entry, but whether *this
sample* carries the response. That is a different decision with a different
null: a 1% false-call rate over single generated receptors is not a 1% rate over
a sample holding thousands of them.

```sh
vdjmatch bet samples.tsv --null reference \
  --vdjdb reference.tsv.gz --control control.tsv.gz \
  --pgen-mismatches 1 --mock-policy pgen --mock-replicates 200 --seed 42 \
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

| Reference | Python | CLI |
| --- | --- | --- |
| Official vdjdb-db release | `Annotator.latest()` | `vdjmatch match queries.tsv` |
| Your VDJdb-format table/archive | `Annotator.from_path("reference.tsv")` | `vdjmatch match queries.tsv --reference reference.tsv` |
| Your labeled chains or pairs | `Annotator.from_labels(rows, locus="TRB")` | `vdjmatch match queries.tsv --reference labels.csv --reference-format labels --locus TRB` |

`--vdjdb` remains an alias for `--reference`. Ordinary queries retain exact matches.
Use `--exclude-exact` only when explicitly evaluating a classifier or assessing
record reliability; it filters hits while retaining the complete reference model.

A simple single-chain reference needs `junction_aa,label` (or `epitope` instead of
`label`). Supply `--locus TRA/TRB` or a reference `locus` column. For paired tables,
use `junction_aa_alpha,junction_aa_beta,label` and add `--paired`; each reference row
links its actual TRA/TRB pair. V/J, species and MHC metadata are optional. Missing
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
Run [the synthetic single/paired example](examples/labeled_references.py) for a
complete Python example.

## Documentation

| Need | Guide |
| --- | --- |
| Learn the workflow | [Getting started](https://docs.isalgo.dev/vdjmatch/tutorial.html) · [Rendered notebooks](https://docs.isalgo.dev/vdjmatch/notebooks.html) |
| Annotate a cohort or use an offline reference | [How-to guides](https://docs.isalgo.dev/vdjmatch/how-to.html) · [Runnable examples](https://docs.isalgo.dev/vdjmatch/examples.html) |
| Look up inputs, options and outputs | [CLI reference](https://docs.isalgo.dev/vdjmatch/cli.html) · [Python API](https://docs.isalgo.dev/vdjmatch/api.html) |
| Understand methods and formulas | [Scoring](https://docs.isalgo.dev/vdjmatch/scoring.html) · [Evidence and calibration](https://docs.isalgo.dev/vdjmatch/explanation.html) |
| Test repertoire enrichment | [Matching, nulls and count units](https://docs.isalgo.dev/vdjmatch/repertoire-method.html) |
| Estimate precursor frequency | [Method](https://docs.isalgo.dev/vdjmatch/pgen.html) · [Experimental compendium](https://docs.isalgo.dev/vdjmatch/compendium.html) |

The legacy Java/Groovy implementation remains on [`legacy-java`](https://github.com/antigenomics/vdjmatch/tree/legacy-java)
and [Java tag 1.3.1](https://github.com/antigenomics/vdjmatch/tree/1.3.1), with
JitPack artifact `com.github.antigenomics:vdjmatch:1.3.1`.

## CPU budgets

`threads=0` selects the available physical cores, constrained by CPU affinity,
scheduler allocation and container quota. On a fully allocated 20-core/40-thread
host, automatic selection uses 20 workers. Use `1` for serial work; an explicit
positive count may use logical CPUs within the allocation.

Sample workers keep their inner numerical kernels serial.

## License

ISALGO LAB Academic and Non-Commercial Research License v1.0. See [LICENSE](LICENSE).
