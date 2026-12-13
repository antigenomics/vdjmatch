# Advanced VDJmatch workflows

## Reproduce a manuscript result

Start with the [reproduction guide](../../../docs/reproducing.rst) and the
manuscript's `ANALYSIS_SCRIPTS.md`. Distinguish a document rebuild from a
fresh assay run. Use the deposited tables for typesetting. For an authorized
recomputation record the scenario's software revisions, raw input hashes,
reference population, model, scoring options and output manifest. Write to
a fresh directory. Compare outputs on identical rows, targets and receptor
views before changing a published table. Use current code for new analyses.

| Assay | Decision and denominator | Exact evidence in the hit list |
| --- | --- | --- |
| TCRvdb | Declared target per construct, definitive CD69 outcomes per target and view. Retain ambiguous outcomes in cohort accounting. | Keep |
| Measured NLV | Binding to NLVPMVATV separately for TRA and TRB | Exclude only exact hits supported solely by issue 252 |
| ELA–LLL–LLW | Three-way assignment on the declared mini-database, confusion counts and macro recall | Mask exact junction hits |

Keep the full model fixed. `--exclude-self` removes a row diagonal, so it
cannot implement any of these assay policies. Use the recorded `score`
recipe. Neither nearest distance nor sample coverage reproduces the
inverse-rank decision. The Figure 4 projection places self first and
truncates to 14 other keys in stable order, recording overflow ties.
`--nearest 14` would retain all boundary ties.

## Build a clustering graph

Keep the complete population, including isolated rows. Use a single
distance build for all reductions that share the same rule and radius.
Avoid nearest-only truncation and null placeholder edges. Match the ID
column on both axes to the population. The [nine-row TRB lesson](../../../examples/clustering.ipynb)
writes `population.tsv`. Its illustrative settings apply to that fixture.

```sh
vdjmatch dist population.tsv --id-col receptor_id --output edges.tsv
vdjmatch cluster --edges edges.tsv --population population.tsv --min-points 3 \
  --eps 8 --output clusters.tsv
```

The fixture produces 81 ordered links and eight cluster members. Left join
members to the nine input rows by `receptor_id` to recover the unassigned row.
For large populations, choose a justified search ceiling before writing edges.

Historical commands with `--reference cohort.tsv` default the reference
axis to row positions unless `--reference-id-col` is supplied. Omitting
the reference inherits the query IDs. Reproduce the original axis choices,
diagonal, search ceiling, core size and geometry. Mutual reachability
raises distances to at least both core distances. A truncated search can
censor the knee. Length normalization needs both junction columns for pairs.

For a separate descriptive summary of a same-population graph, decide
whether self support belongs in the count. Including every diagonal can
make the overall union cover every row. If measuring support from other
rows, remove only the diagonal by shared row ID in the summary input.
Preserve the original graph for clustering. Keep repeated junctions distinct.

## Calibrate decisions

For ordinary `annotate` use the matched reference ZIP and one
`--score-null-dir` per primary locus. Preserve the reference population,
scorer, exact policy and selection rule. Count a tied null maximum once
in the tail and keep unsupported queries in the denominator. Ties abstain
at selection. Do not transfer a marginal cutoff to paired or any-chain
decisions. Use paired tables with their producing manifests and verify
the recorded digests. See [score definitions](../../../docs/score-formalism.rst).

For a reference-wide diagnostic, distinguish exact database membership
from the control-based probability in `database-evidence`. Historical
combined calibration uses `vdjmatch.replay.combined_calibration`. Keep
control and cutoff recipes separate. See [control calibration](../../../docs/control-calibration.rst).

## Interpret repertoire evidence

Preserve the endpoint, clonotype definition, chain and gene gates,
sampling depth, matching law and correction family. Technical replicates
are distinct libraries from the same donor. Count observed and matched mock
panels with identical rules. A descriptive union of neighbors cannot
replace the mock-panel distribution, empirical P value or adjusted q value.
Keep read abundance, clonotype richness, generation probability and
precursor frequency separate. Use the [repertoire method](../../../docs/repertoire-method.rst)
to distinguish full-depth curve means from raw record counts.

For an authorized fresh run, calculate generation probabilities within
that run using the specified model and mismatch policy. Do not create
persistent Pgen banks. Check [Pgen and precursor estimates](../../../docs/pgen.rst)
before interpreting expected cell counts.

## Choose a reference diagnostic

Use `reference-structure` for length, gene, motif or graph summaries and
`reference-coverage` for occurrence-based coverage. Keep junctions, gene
clonotypes and read counts separate. A degree-derived coverage proxy
cannot estimate unseen clonotypes from read occurrences. See
[structure and rarefaction](../../../docs/score-structure.rst) and the
[command reference](../../../docs/cli.rst) for the applicable units and inputs.

The [gallery](../../../docs/notebooks.rst) separates executed examples
from research drafts. Use the published [human TRB panel](../../../examples/gene_usage.ipynb)
for gene usage and junction lengths. Review saved outputs before publication
and keep identifiable inputs, mappings and execution logs private.
