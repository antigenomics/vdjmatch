---
name: vdjmatch
description: Rank peptide–MHC evidence for human and mouse TCRs using inverse-rank scoring against VDJdb or custom references, with optional matched null calibration.
---

# VDJmatch repertoire annotation

## Reproduce a run

Use the latest corrected scorer and rebuild calibration from the raw query banks
with the same reference and settings. Record the source revision, input digests
and invocation. Keep superseded benchmark values in ignored local Markdown
(`BASELINES_local.md`). Keep run directories out of version control.

## Choose the reference

Start with `vdjmatch annotate` or `annotate_repertoires`. Omit the reference
to fetch the package’s pinned VDJdb release, supply a pinned ZIP for reproducibility, or pass a VDJdb-format
custom table with species, V genes and peptide–MHC labels for ranked evidence.
Match the score policy, selection policy and reference ZIP to the null bank
when reporting calibrated calls.

For fixed-scope matching, use `Annotator.latest()` for official vdjdb-db, `from_path(path)` for custom
VDJdb-format data, and `from_labels(rows_or_table, locus="TRA"/"TRB")` for simple
`junction_aa,label` references. Three-value rows or wide alpha/beta junction
columns define real pairs. `match --reference PATH --reference-format labels`
uses the same direct index; add `--locus TRA/TRB` or `--paired` as appropriate.
Labels need no V/J, MHC or species boilerplate and skip reference diagnostics.
Exact hits are retained in ordinary queries. Exclusion is explicit classifier
assessment/record reliability, never an ordinary-query default. See
[reference interfaces](https://docs.isalgo.dev/vdjmatch/api.html#user-owned-labeled-references).

## Input and calibration checks

Prefer `junction_aa` over `cdr3_aa`. A legacy CDR3 field must include the
initial cysteine. Supply `--locus TRA` or `--locus TRB` when V is missing.
Accept both `v_call_alpha/beta` and `v_alpha/beta` on genuine pairs. Preserve
exact alleles, use `*01` for bare genes when available, then a same-gene
template. ARDA can suggest a missing gene from the junction. Check
`v_fallback_a/b` and `v_proposals_a/b` in the query table. Multiple proposals
mean the chosen allele is uncertain.

`--species` selects receptor organism. `--antigen-species`, `--epitope`,
`--mhc-a` and `--mhc-b` subset the reference and change competition. Use
`--mhc-a` for class I heavy chains, `--mhc-b` for DRB, and both for DQ or DP.
For calibrated calls keep the matched full reference and filter the output.
Calibrate tied maxima with the full null denominator while ties abstain.
Do not reuse banks from an earlier scoring rule.

For edit search, retain `--soft-v` unless disabled with `--no-soft-v`. It
weights CDR1/CDR2/HV4 residue differences by BLOSUM62. Use `--match-v`
for hard gene matching. The `pgen` command defaults to the bundled isalgo
model and one mismatch. Supply `--model-path` to override the raw model.
Compute Pgen in the current run. Do not build or reuse computed Pgen banks.

## Read before selecting a scorer

Read [the scoring evidence and definitions](https://docs.isalgo.dev/vdjmatch/scoring.html) before
choosing a fuzzy mode.
Preserve one-mismatch matching; prioritize BLOSUM62 and the established
end-anchored positional-BLOSUM62 recipe for the legacy kernel paths.
Ordinary annotation uses empirical VDJAM with the pair-relative junction
prior. Templated CDR1, CDR2 and MHC-facing framework positions use
BLOSUM62 Gram penalties scaled by the unrounded VDJAM ceiling divided
by 26. The optional `cdr12plus` replaces framework with HV4.
For a supported single chain, `score --score-matrix rearrangement`
selects the codon-derived VDJAMr table for that species and locus.
In the historical standardized co-staining comparison, VDJAMr assigned
714 of 1,218 correctly (macro recall 0.5379) and VDJAM assigned 725 of
1,218 (0.5372). These figures describe that comparison only.
Reuse `match.regions.significance_weights/significance_pssm` and the existing
historical matcher. Mode availability is not evidence of improved accuracy.

For the **VDJmatch score**, see the
[score and decision equations](https://docs.isalgo.dev/vdjmatch/score-formalism.html).
The benchmark neighbourhood score is `score --neighborhood inverse-rank
--score-matrix vdjam --score-regions cdr12-fmu --score-position-weighting auto`.
These are the current defaults. Ordinary `annotate` resolves the same
geometry and uses the inverse-rank reducer. Each rank combines mean target
distance inside its tie-inclusive radius with Jeffreys-smoothed enrichment
over compatible other-peptide keys. Combine rank scores with weight `1/i`
at rank `i`. Record the command, reference and receptor view for comparisons.
Evaluate TCRvdb with the final read-derived CD69 calls across all eight targets.
Retain exact hits on TCRvdb. For measured NLV exclude only sole support
from `--exclude-source-exact https://github.com/antigenomics/vdjdb-db/issues/252`.
Use `--exclude-exact` on the ELA/LLL/LLW three-label mini-database.
Keep ambiguous assay outcomes in cohort accounting. An absent or nonfinite
prediction is an error for either definitive outcome. The Immunity validation
fractions enter only the supplementary threshold comparison.
Keep TCRvdb, measured NLV, and ELA–LLW–LLL as separate benchmark cohorts.
TCRvdb was compiled without those two experimental series. Their records
may be present in VDJdb, so verify reference and model exposure separately.
The archived competitive reducer `S=-d1-gamma*X+b*G` and its assay-specific
diagnostics are documented with their historical settings in the score
formalism. For current scoring, compare both chains to the same linked
reference pair. Apply benchmark exact exclusion to hit lists with the
reference model held fixed. Calibrate the finite maximum with a matched
bank. At threshold `z`, count each null query with maximum at least `z`
once, including tied maxima. Divide by all null queries, including unsupported
queries. A tied query still abstains. The ordered cutoff excludes its boundary tie.
No-score rows always abstain, even when their placeholder E is zero.
See the [ordered calibration formalism](https://docs.isalgo.dev/vdjmatch/score-formalism.html#calibration-from-an-ordered-null-sample).
At a common cutoff use the final call rate after abstention as `FPR`.
Then `Q*FPR` estimates expected false calls for `Q`
opportunities from the same null source. Sample enrichment uses the
same endpoint in observed and Pgen-matched mock panels.
The accepted yellow-fever curve-mean decision uses its positive-hit mock
tail and donor/day correction.

For motif diagnostics, retain the fixed target counts and two prior
observations for either motif length. When refining paired motif ranks,
replace missing chain evidence by zero before taking the minimum.
Keep the original winning tier and no-hit cells. For organizer-assay
ranking, use the packaged width and exponent on the supplied
same-target groups.

For epitope structure, define the vertices, radius and gene gates before
computing a degree histogram. Use the existing graph acquisition and
vdjtools subset-rarefaction APIs. Keep library reads, reference keys and
graph vertices as separate sampling units. A matched-subset read curve
uses the original eligible library depth. The archived clustering benchmark
uses reciprocal k-NN on weighted pairwise distances with all boundary ties
retained. The archived
target score instead uses the fixed target and competitor panels. A common
score cutoff reproduces exact or Hamming calls only when the score ordering
strictly separates the two membership sets. Full ungapped junctions,
uniform mismatch costs and disabled loop and evidence terms recover
per-target Hamming membership. For a chain-specific radius on an
observed pair use the maximum of its two chain distances before
minimizing over paired-chain reference keys. See the
[structure and rarefaction equations](https://docs.isalgo.dev/vdjmatch/score-structure.html).

For contact-derived geometry research, align native structural positions in
IMGT order and smooth frequencies using resolved-stratum counts. Use the
valleys to define windows and retain measured positive sites. For weights
`f` and VDJAM site costs `delta`, compare the fixed-denominator mean
`sum(f*delta)/sum(f)` with the effective-width sum using
`sum(f)^2/sum(f^2)` as the width. Check native wins and every frozen endpoint
on the same cases before carrying a geometry through the remaining benchmarks.
When testing a coupled TRA–TRB term, estimate edge weights on structures
that resolve both sites. Normalize the weighted product of the two VDJAM
site costs by the edge-weight sum and the maximum single-site cost.
For the benchmarked human research extension, add one thirty-second of
that result to each paired-chain target distance before ordering hits. Keep
the native competitor distances and frozen fallback for missing templates.
Use the species-specific observed pair weights. The class-I atlas supports
54 human and 31 mouse V-domain pairs, including 29 shared pairs. The
paired performance checks use the human weights and human queries.

Matrix derivation is research-only. Use the companion analysis repository’s
`scripts/vdjam/derive_matrices.py` and `matrix_models.py`, pinned to vdjtools>=5.9.0
for mixed-origin work. Read the
[origin-aware formalism](https://docs.isalgo.dev/vdjmatch/rearrangement-origin.html) before interpreting.
Keep penalties, full kernel scores and sample-level P-values separate.
Positive kernel support alone is not a calibrated precision threshold, and
nominal-radius pruning drops its outer-ladder contributions.

`reference-structure --control` exports length KL(reference||control) and
equal-mixture Jensen–Shannon divergence in bits per junction/V/J key in
`.spectratype.tsv`. Unsupported control lengths give infinite KL; JS remains
bounded by one bit. `.degrees.tsv` includes self-inclusive degree, and
`.graph-acquisition.tsv` interpolates expected edges and connected sampled
vertices of the fixed Hamming<=1 graph without replacement. These are
descriptive effects, not class support tests or unseen-family coverage.
Add `--publicity` to search all reference junctions against unique control
junctions in one native Hamming<=1 batch. Summary fields retain valid source
record counts, matched records and record/control pair denominators.
Structure summaries include uniform-vertex binary-similarity Hill0/1/2,
Shannon-equivalent entropy and N/Hill enrichment from existing graph degrees.
Degree+1 Chao1/coverage is explicitly a synthetic degree-mass proxy; actual
occurrence-based coverage remains in `reference-coverage`.
`reference-structure --motif-mode full20 --epitope-idf` emits full20 exact3
and single-X wild4 views, with distinct V/length-conditional epitope-document
IDF and control rarity. Index profiles preserve core3 support and add the
separate full20 union's selection-aware class and marginal any-chain support.
`score-confusion candidates.tsv --truth truth.tsv --profiles profiles.tsv`
exports source-eligible per-epitope TP/FN/FP/TN, MCC and balanced accuracy from
complete explicit scorer dispositions. Ties, multiple truth labels and no-hits
are retained. Exact-hit filtering belongs to the producing scorer.
Its `.class-groups.tsv` uses equal-epitope means/medians/ranges and explicit
defined denominators for alpha/TRA, beta/TRB and joint/paired panels. Paired
eligibility requires at least 30 source records on one chain, never a sum of small chains.
New degree/Hill/Chao/acquisition indices use allele-pooled junction/V-gene/J-gene
clonotypes and keep unresolved categories; `.clonotype-degrees.tsv` reports
their self-inclusive degree histogram. Legacy `hamming_*`/`.degrees.tsv`
statistics remain junction-only.
`--neighbor-draws 200` exports uniform same-N clonotype background draws from
VDJdb and optional control. One native graph batch per sampled population;
shared nested prefixes across N. These are background distributions, not
bootstrap CIs or knee-selected statistics.
For a fresh classification rebuild use `reference-profiles --vdjdb RAW
--output-prefix NEW --threads 4`. It rebuilds raw graphs/shuffles on every call;
`index` publishes a hashed bundle. Ordinary annotation builds its index
in memory from the raw reference. The fresh
manifest checks package source, actual native bytes and raw identities.
New profile nulls default to 999 label shuffles (`--shuffles`, minimum 200).
Diagnostic matched-control and Chao-bootstrap defaults are 200 replicates.
Permutation/matched-control envelopes are not Efron bootstrap CIs.

Use the installed `vdjmatch annotate` command or Python `annotate_repertoires`.
Read [README.md](../../README.md) for input schemas and [CLI documentation](https://docs.isalgo.dev/vdjmatch/cli.html)
for advanced scorers. Run `vdjmatch annotate --help` to verify installed options.
Use released `seqtree>=1.5.2` and `vdjtools>=5.10.0` for native search, ingestion and abundance statistics.
The ordinary `curated-benchmark` population excludes KLGGALQAK and PMID 40498839
source records. Use `--reference-population all-valid` to reproduce the retained
uncurated reference baseline.

```sh
vdjmatch annotate airr_directory/ --threads 4 -o annotation
vdjmatch annotate --metadata samples.tsv --vdjdb reference.zip --threads 4 -o annotation
```

Metadata has `path` and optional `sample_id`; relative paths resolve beside the
metadata TSV. Directory entries must be repertoire tables and have unique names.
Omit `--vdjdb` to fetch the current reference; use an explicit offline reference
for reproducible comparisons.

```python
from vdjmatch import annotate_repertoires
result = annotate_repertoires("airr_directory", reference="reference.zip",
                             threads=4, output_prefix="annotation")
queries, selections = result["queries"], result["selection"]
```

- AIRR sequences are anchor-inclusive `junction_aa`, with `v_call` and `locus`.
  Never fabricate anchors from bare AIRR `cdr3_aa`.
- Simple tables use `locus`, `v`, optional `j`, and `junction_aa`.
  Unique amino-acid clonotype panels collapse the supplied V/junction/J key
  and sum counts; retain different J calls and do not deduplicate by nucleotides.
- Long pairs link TRA/TRB rows by the supplied cell/pair/clone identity. Wide pairs
  use `junction_aa_alpha/beta`, `v_alpha/beta` and optional `j_alpha/beta`.
  Keep clone and clonotype IDs separate; never select one ambiguous chain silently.
- Auto locus routing is the default. Use `--locus TRA`, `TRB` or `paired` explicitly
  when the intended population cannot be inferred, including incomplete pair cohorts.
- Keep `sample_id` and source identities when joining outputs. Retain no-support,
  invalid and missing-chain dispositions; these are not experimentally negative labels.
- Ordinary human and mouse annotation defaults to the VDJmatch score. Use one matching
  `--score-null-dir` per primary locus for calibrated calls. Without a bank,
  `score` ranks evidence and `selection_status` marks ambiguous or unsupported
  queries. Paired inputs report marginal TRA/TRB evidence in separate ranking
  tables. Apply null cutoffs only to the primary selection. Annotation has one
  scorer; there is no scorer to select.
- Ordinary annotation retains exact hits and conflicting-label ambiguity.
  `--exclude-exact` is the explicit benchmark option.
- Annotation exports the selection. `vdjmatch evidence` is the separate command that
  exports per-target evidence and candidates; its memory grows with queries ×
  targets, and `--epitope` restricts its requested targets there.
  `--kernel-scorer` selects its kernel variants;
  see the CLI documentation for recorded geometry recipes. Calibration does not
  transfer between scorers, geometries or selection procedures.
- Ordinary annotation and public `Annotator` searches default to `threads=0`
  (allocated CPUs); a positive count selects a smaller budget. Import the API
  before initializing Polars. VDJtools owns shared runtime setup and resolves
  native batches to one thread inside its sample workers; oversized positive
  requests are capped to the allocation. An already initialized table pool
  that exceeds the budget raises an error. Keep queries in population
  batches; do not wrap search in a per-receptor multiprocessing pool.
- Use matrix-relative distance settings for comparisons. The shortlist API's
  omitted radius and stem4 reference-call geometry derive their scales from the
  selected matrix. Historical absolute overrides remain explicit reproduction
  options; a censored sparse distance is not an uncensored nearest distance.

## Further reading

Read [advanced workflows and contracts](references/advanced-workflows.md) for calibration, reference diagnostics, scope evidence and repertoire inference.

For paired-score producer digests and equal-tail recipe compatibility, see
[advanced workflows](references/advanced-workflows.md).
