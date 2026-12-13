# Changelog

## 1.8.0 — 13 December 2026

- Find neighbors with `receptor_distances` or `vdjmatch dist`. Retain ties,
  filter self links and report unmatched queries. Repeated input paths now
  share one read and one normalization while preserving both ID columns.
- Count overlapping hits once per sample and query group with
  `summarize_neighborhoods` or `vdjmatch summarize`. The notebook gallery
  adds published human TRB and paired mouse receptor panels.

- Scale templated BLOSUM62 penalties to the VDJAM junction ceiling. Correct
  human TRB retention and keep mouse TRB independent of human trimming data.
  Rebuild matched calibration banks before applying thresholds.
- Resolve missing V calls by gene or junction, report fallback ambiguity and
  preserve paired V/J columns. Calibrate tied maxima while abstaining on ties.
- Add reference filters to `annotate`, aligned soft V weighting and an opt-out
  to `match`, and bundled raw models to `pgen`. Use `vdjmatch.replay` for
  archived workflows. Redundant internal replay import paths were removed.
  Import `calibrate_combined` from `vdjmatch.replay.combined_calibration`
  and replace `vdjmatch.match.pssm` with `vdjmatch.replay.pssm`.

## 1.7.2 — 13 December 2026

- Resolve annotation defaults in the shared scorer. Remove the unreachable
  non-neighbourhood branch and read cohort reference keys directly from the runner.
- Add a direct link to the workflow PNG and use the same image fallback as mhcmatch.
  Align the skill with the installed command options and calibration rules.

## 1.7.1 — 13 December 2026

- Restore the workflow infographic in the README and documentation homepage.
  The diagram uses the manuscript’s pair-relative VDJAM distance, inverse-rank
  neighbourhood score and matched-reference repertoire workflow.

## 1.7.0 — 13 December 2026

- vdjtools 5.10.0 handles repertoire overlap and TCRnet directly through seqtree.
  VDJmatch preserves its overlap and finite-control E-value entry points.
- `annotate`, `score` and `dist` share the current scoring geometry. Historical
  producers remain available for replay. `match --score-matrix` is the documented
  spelling and `--matrix` remains accepted.
- `vdjmatch.io.read_table` provides unnormalized repertoire table input. AIRR
  scoring requires anchor-inclusive `junction_aa`. Historical non-AIRR columns
  follow their producer conventions.
- Contact and aligned V-region resources are checksum-tested. Calibration banks
  remain bound to their exact scorer and reference.

- Native VDJAM scoring in `score`, `annotate` and `dist` uses the bundled AIRR Control
  junction counts by default. Recalibrate null scores before applying cutoffs from
  earlier versions. The manifest identifies the three count tables by digest.

- Native VDJAM search uses the same integer cost grid as geometry, including the cysteine
  and padding ceiling. Raw alignment similarities retain their previous values.
- Adaptive paired first-hit estimates use observed marginal control frequencies.
  The output includes both denominators and the joint count. Use `legacy=True` to
  replay the historical Poisson tail and zero-count substitution.

- `annotate` exposes the options its scorer accepts. Use `evidence` for neighbourhood
  diagnostics. `cluster` consumes distances from its edge table. `score` defaults to
  human receptors. Pass `--species mouse` for mouse input.
- Fresh Pgen estimates use inclusive Hamming-one mass. Choose `--mismatches 0` on
  `pgen` or `--pgen-mismatches 0` on repertoire commands for exact-probability replay.
- Ordinary searches build their indexes from raw reference data in memory. Explicit
  `index` and `update` commands export freshly built reference assets.
- V-agnostic first-hit calculations accept V-annotated scan records. Germline prior
  counts stay fixed under exact-hit exclusion. Region rescoring applies the VDJAM
  cysteine ceiling in the region scorer’s native units.
- Fixed-target distances apply measured contact weights once. Selecting CDR1 and CDR2
  excludes the separate CDR2.5 adjustment, including when MHC-contact framework
  positions are scored. Score manifests record the selected region weights.
- `score-targets` accepts rectangles without the obsolete `background` and
  `source_log2` arrays. Older rectangles still work. Remove `--second-hit-gap-weight`
  from commands that used it.
- `repertoire-exact --matcher vdjmatch` uses each observed or mock panel and the
  supplied cutoff. Remove `--competitors` and `--competitor-mhc` from older commands.


- **A catalogue search no longer recomputes what the query does not change.** Three
  pieces of the search depend only on the reference and were being derived again for
  every query block or every declared target: the reference side's trimmed per-residue
  weight rows, the reference's own MHC labels under the comparison convention, and each
  restriction pool's background. `vdjmatch score` and `vdjmatch annotate` against the
  human TRB catalogue fall from 55.8 to 40.8 ms per query, a 27% cut, with every output
  table byte-identical: the arithmetic is the same arithmetic, done once. `bench/speed.py`
  is the harness that found it -- it times each verb a user runs at two input sizes and
  splits the wall time into the part that does not depend on the input and the part that
  does, which is the split a single total hides.

## 1.6.1 — 11 December 2026

1.6.0 was tagged but never reached PyPI: its wheel smoke caught the first item below and
the publish job uploaded nothing. 1.6.1 is the first release of that work to be
installable, and everything in the 1.6.0 notes below applies to it.

- **Ordinary annotation and the benchmark now return the same number for the same
  receptors.** `vdjmatch annotate` named the substitution table and nothing else, so its
  distances reached the reducer in native cost units -- hundreds -- and were added to an
  evidence term in bits with a coefficient of one, which made the evidence term
  numerically invisible. One demo pair scored -976.415 under annotation against
  -0.01694575641949503 under the rule every benchmark lane runs. Both entry points now
  resolve the table, the germline regions, the position weighting and the deployed
  distance unit through one function, and `vdjmatch score` resolves that rule whoever
  built its arguments, which also corrects `mouse-paired-rank`. `annotate` gains
  `--score-position-weighting` so the third part of the rule can be named where the other
  two already could.
- Annotating with a null directory no longer fails when a query ties. The cutoff, the null
  tail and E are properties of a query's score, so the calibration is fitted and applied on
  the query axis and joined onto every row that query owns.
- `vdjmatch score --withhold-peptides` is gone with the kernel ladder it belonged to; the
  removal is recorded under 1.6.0, where it happened.
- **Both cluster-selection arms are now measured on every balanced VDJdb lane** — two
  species, three receptor views, two MHC classes — in one run at this release. Ranking
  clusters by neighbourhood enrichment raises purity at matched retention in **12 of 12**
  lanes, by +0.0205 to +0.2500; `--method hdbscan` raises it in **10 of 12**, by +0.0178
  to +0.2001, and in the other two retains past the reach of the radius ladder it would be
  compared against. The two lanes quoted in the 1.6.0 notes above were measured on edge
  lists built before the geometry unit was corrected in that same release, so they are not
  reproducible at this one; the human TRB MHC II gate gain reads +0.2285 at retention
  0.1371 here, against +0.1719 there.

## 1.6.0 — 10 December 2026

**Behaviour changes.** Two of these alter numbers a 1.5.x run would have produced, so a
saved radius factor or a recorded clustering is not comparable across the boundary.

- The geometry unit is a real substitution, `u = 1453.2629253072748`, replacing an invented
  `(C, B)` padding entry of 1,885 that exceeded every genuine substitution. That entry set
  `distance_units()`, the radius factor and the gap cost, so a gap block was charged 1.28
  maximal substitutions — **a 28 % undeclared bias against indels**, now removed. Every
  caller reads the unit from one place.
- `vdjmatch cluster --geometry` now defaults to `mutual-reachability` rather than `raw`.
  Measured at matched retention over 65 (cohort, retention) cells across 13 cohorts it
  gains 0.0443 adjusted Rand on `raw`, better in 48 of them, for 0.0266 purity. `raw`
  remains available and is the preserved baseline every clustering recorded before this
  release was read at.

- `.selection.tsv` carries one row per query **per selected target**. Where several pMHCs
  carry equal support the query now appears once for each of them rather than being
  reported as `ambiguous` with nothing named: which of them matters is the reader's
  question — they may be filtering by peptide, by HLA restriction, or by how deep the
  reference is — and an annotation that names nothing cannot be filtered at all. Those
  rows still carry `selection_status` `ambiguous`, so a caller that needs exactly one
  answer per query can drop them. `.queries.tsv` is unchanged at one row per query.

**New.**

- `vdjmatch cluster --method hdbscan` keeps whichever clusters persist longest across the
  whole range of radii instead of cutting the hierarchy at one, which is what a population
  dense at several scales needs. It adds no parameter: `min_cluster_size` is
  `--min-points`, and the transform is the mutual reachability above. Measured against the
  DBSCAN ladder at matched retention it gains 0.1052 purity on the balanced human TRB MHC
  class II lane and 0.2435 on class I. Needs the `diagnostics` extra.
- `vdjmatch cluster --pgen-features` reports a neighbourhood-enrichment score per receptor
  and per cluster: neighbours within the radius over the mass the rearrangement model puts
  in that neighbourhood, which separates a receptor whose neighbours were selected from one
  whose junction is merely generic. Only the ranking is used, so no conversion between
  scoring units and a Hamming-one mass is assumed and no constant is fitted. Ranking
  clusters by it raises purity from 0.5795 to 0.7514 at matched retention on human TRB MHC
  class II. It gates nothing on its own.
- `vdjmatch cluster --geometry length-normalised` measures the radius as a cost per
  residue.

**Removed.**

- `vdjmatch.match.unified` and the kernel-ladder scoring arms it carried. The scoring route
  resolves to one rule; the panel-evidence and historical-PSSM paths that remain reachable
  moved to `vdjmatch.evalue.panel_evidence` and `vdjmatch.match.pssm`.
- `vdjmatch score --withhold-peptides`, which belonged to that route. A leave-peptide-out
  replay is `vdjmatch reference-calls --leave-epitope-out`, which removes full peptide
  memberships before counts, population sizes and exclusivity; hiding one peptide from the
  hit list alone stays `--withhold-epitope` on the neighbour verbs.

**Internal.** DBSCAN is vectorised — core mask by binary search on the sorted rows,
connected components of the core-to-core subgraph, border points taking the lowest-numbered
cluster holding a core neighbour — and pinned label for label against the previous
seed-order scan over two population sizes, three `minPts` values and 25 radii.

## 1.5.3


- Preserve source substitution precision in neighborhood scoring and dense
  distance calculations. Require seqtree 1.5.1 for floating-point endpoint alignment.
- Derive junction-context substitution costs from local-to-pooled expected
  loss ratios, anchored to the empirical VDJAM penalties.
- Record the resolved geometry in score manifests so calibration can verify
  the scoring rule used for the query and background.

## 1.5.2 — 5 December 2026

Single-chain source-exclusion replays now export the exact-hit eligibility of each
target membership, so comparison methods can apply the same filter. Ordinary
annotation retains exact hits. Calibration now checks the resolved scoring geometry
of query and null manifests. Plain inverse-rank runs also report the winning
target's relative support. The experimental C1 distance lookup has been retired.

`score --score-mhc-class` now applies the requested contact stratum. The pooled
default is unchanged. `dist` now resolves its advertised VDJAM default and the
species- and locus-specific `rearrangement` matrix. Use `--score-matrix clipped`
to reproduce the implicit matrix used by `dist` in 1.5.1. Naming a scoring
matrix or region in ordinary annotation now selects the requested VDJmatch
geometry instead of silently routing to the legacy kernel.

## 1.5.1 — 4 December 2026

**The declared scoring rule now reaches every scoring path.** `--score-matrix`,
`--score-regions` and `--score-position-weighting` were accepted, recorded in the run
manifest, and then ignored by three of the four paths that open distance blocks:
`--maxima-only` (`_winner_maxima`), the plain competitive path (`_base_scores`) and
`--withhold-peptides` (`_withheld_scores`). Each built its distances with the built-in
clipped geometry whatever the caller named. Only the `--neighborhood` path honoured them.

The defect predates 1.5.0 and was invisible while the shipped default was clipped on both
sides. Making `vdjam` the default in 1.5.0 put a different table in the precomputed V loops
than in the distance, so the silence became an error — `vdjmatch score --locus paired`
raised "precomputed V loops require matching substitution costs". The 1.5.0 wheel smoke
test caught it and the publish job uploaded nothing, so 1.5.0 was tagged but never
installable; 1.5.1 is the first release of that work to reach PyPI.

**No published number is affected.** Every benchmark lane runs `--neighborhood`, which
always received the options. What was wrong is what an ordinary `--maxima-only` or
competitive run did with a named rule, and from 1.5.0 that run raised rather than scoring
quietly with the wrong table.

Two tests pin it: one asserts each of the three functions takes `distance_options`, and one
parses `cli/score.py` and fails on any `_distance_blocks` call that forwards no part of the
rule, so a new path cannot reintroduce the gap by omission.

## 1.5.0 — 4 December 2026

**The shipped default is the rule the benchmarks report.** Until now the package compared
receptors with `clipped` costs over `cdr12plus` at uniform position weight, while every
number in the manuscript was measured with `--score-matrix vdjam --score-regions cdr12-fmu
--score-position-weighting auto`. An ordinary annotation therefore did not score receptors
the way VDJmatch is described as scoring them. The measured rule is now the default, so a
benchmark lane and an ordinary run agree without the caller restating anything. The three
names are measured choices, not tuned ones: `vdjam` is the published rearrangement-derived
table, which unlike `clipped` admits a Karlin-Altschul scale; `cdr12-fmu` is the IMGT
decomposition with the framework positions the contact atlas measures against MHC and no
CDR2.5 pseudo-loop; `auto` shapes the junction by the non-templated share where the
recombination model says the locus carries a D segment, and leaves it flat where it does
not — including on a substituted geometry, which carries no per-position weights, so the
default resolves there instead of refusing.

To reproduce a pre-1.5.0 run, name the old rule: `--score-matrix clipped --score-regions
cdr12plus --score-position-weighting uniform`.

**`--neighborhood knn-density`.** The neighbourhood density as a ratio of two
k-nearest-neighbour estimates read at the same radius, so the metric volume cancels and
the score is counts only: `log2(k*N_0 / (N_e*n_0(r)))`, bits of local target density over
background. It fixes the neighbourhood size and lets the radius move, which is what makes
targets of very different reference counts answer the same question. `k` is not fitted:
`KNN_K = 2` is DBSCAN's minPts less the point itself. Measured on TCRvdb it is behind the
default everywhere. Measured on the LLL-LLW-ELA mini-database, whose three targets differ
in reference mass by 10.3x, it does what the ratio form predicts and still loses: recall
rises on both minority classes (+0.0687 and +0.1839, the larger gain on the smaller class)
and falls 0.3308 on the dominant one, macro recall 0.5126 -> 0.4865. Shipped as a
comparator, not promoted.

**`--score-matrix rearrangement` reaches `score`.** The name resolves per run to
`rearrangement-<species>-<locus>`, the log-odds table of the recombination model that made
the receptors being compared. `rule_options` could resolve it but `score` — the verb every
benchmark lane runs — read the option raw, so the arm was reachable in principle and
unmeasurable in practice. A paired run raises rather than scoring two chains with one
chain's prior.

**`vdjmatch background`.** Draws a declared null from the rearrangement model
(`vdjtools.model.generate`) or declares an observed control repertoire, writing both as
the long query table `score` reads plus a receipt pinning model identity, engine and seed.
`--seed` has no default: a background that cannot be redrawn is not a declared input.

**`matrix-scale --write-cost-table`.** Writes a derived `rearrangement-*` table in the
form the scoring verbs load, so the table a paper prints and the table a score uses are
the same bytes.

**Known defect.** Under `ndn` position weighting the explicit `--neighborhood-cost-table`
path and the named-matrix path disagree: the per-position weights and the table scale
interact, so a table scaled by a constant is not the same distance scaled by that
constant. It affects only that diagnostic option, not the named-matrix path the default
and every benchmark lane run on.

## 1.4.0 — 4 December 2026

**Seven verbs for the de-novo score.** `dist` writes the long query/reference/distance
table the scoring rule defines; `score` replays the frozen receptor score from a release
or a labelled reference; `blast` ranks targets in bits and reports an E-value; `bet` is
the strict Pgen/count-matched repertoire enrichment; `cohort` exports the eligible
benchmark cohort from a release; `cluster` groups a population by density; `evalue`
reports the Karlin-Altschul tail. One scoring rule is shared by every path that scores a
receptor, so no arm can be selected by an option a reader cannot see.

**`vdjmatch cluster`.** DBSCAN over the receptor distance, reading the edge table `dist`
writes, so no distance is recomputed and one `dist` supports every clustering below its
search radius. Connected components at a threshold merge two groups on one bridging edge;
DBSCAN chains only through dense points. The radius comes from the Kneedle knee of the
k-distance curve, scaled by `--eps-factor`, whose default is the value
`mir.bench.metrics.cluster` records for the same correction — the raw knee over-merges.
Two degenerate selections are refused outright rather than reported as radii: a curve cut
by the search radius before it turns, and a knee landing on the curve's own floor.

**`vdjmatch evalue`.** With `N` target keys and `M` control keys, a query with
`n_control` background neighbours is expected to have `E = (N/M)·n_control` target
neighbours by the background process alone. The verb reports that prediction and the
observed count for every query, with both `N` and `M` stated, so the formalism's claim is
testable without labels. Measured against the pinned ISALGO AIRR Control (seed 20260722),
exact hits punctured on both sides, the predicted `E` tracks the observed catalogue
neighbour count at Spearman 0.9426 (human TRA), 0.9407 (human TRB), 0.8142 (mouse TRA)
and 0.9024 (mouse TRB) at radius 3, monotone in radius in every lane.

**`--score-mhc-class`.** The structural atlas measures HV4 (IMGT 81-86) as
class-dependent, and the direction flips with the locus — human TRA puts 7.49% of its
MHC-facing contacts there on class I against 2.54% on class II, while mouse TRA runs the
other way, 2.73% against 8.50%. The contact weights can now be restricted to one class
rather than pooling strata that disagree. Unset pools them, which is what every result
before this release did.

**Fixed.** A per-residue validation in `_trimmed_weight_rows` ran 20,515,962 times per
`score` call, revalidating reference weight profiles that are identical in every block;
it is one array pass per profile now, proven identical on 300 randomised trials.

## Unreleased

**Removed.** 145 tracked files of research scratch: the comparison notebooks, the holdout
scripts whose design the evaluation decision superseded, the `hardcase_prior*` iterations,
the historical scoring appendix and its apparatus, and the `historical-comparisons` and
`legacy-explanation` pages. The author's 1.3.1 audit recorded that none of the benchmark
scripts produces an active manuscript table. The rival adapters stay: `bench/` keeps
GIANA, iSMART, clusTCR and DeepTCR, which are the only path from a published tool back to
its recorded row. Everything removed is in git history at `6a69e91d`. The `bench` extra is
gone; `psutil` moved to `test` and `scikit-learn` to `diagnostics`, which is where the
shipped code that needs them lives.

**Retired.** Thirteen command-line surfaces that only reproduced an arm the deployed
score does not use: `historical-density`, `motif-evidence`, `motif-depth`,
`motif-position`, `anchored-motif-score`, `paired-motif-rank`, `fit-evidence`,
`combine-evidence`, `score-policy`, `equal-tail`, `fixed-scope`, `trained-score`, and the
legacy `neighbours` alias of `evidence`. 40 subcommands remain. The modules stay where
live code imports them. Their documentation and their 67 tests moved to `attic/`, as did
the four `docs/vx-formalism.rst` sections that document a non-default arm.

**Added.**

- `vdjmatch --version`, reporting this package, the native search core, the ingestion and
  recombination models and the VDJdb release a run will resolve.
- An unpinned run resolves a fixed VDJdb release rather than the newest, so the same
  command a month later reads the same catalogue. `--pin latest` and
  `VDJMATCH_REFERENCE_TAG=latest` opt back in; the data tag is independent of the package
  version. `fetch_latest(pin=None)` keeps its existing meaning.
- `VDJMATCH_NO_AUTO_FETCH`, refusing any download while still serving a release already
  staged, and failing with the command that stages it.
- `vdjmatch.reference`: `mark_valid_junctions`, `functional_genes`,
  `read_repertoire_source` and `pgen_model_identity`, the four entry points an analysis
  previously reached through private names. The private names still work.
- `vdjmatch.provenance`, a receipt naming which build and which catalogue produced a
  table; the annotation manifest now records the software stack beside the reference
  digest it already carried.
- A `Reproducing the paper` page mapping each float to the command behind it, and naming
  what is not yet reachable from the CLI.

**Fixed.** The documented substitution cost. The supplement stated
`(4/7)(B_max - BLOSUM62)`; the shipped table is `clip(4 - BLOSUM62, 0, 4)` with zero on
the diagonal, and the two disagree on 438 of 576 residue pairs. No computed result was
affected -- only the description -- and the two are now pinned against each other.

**Engineering.** `ruff` on the shipped tree, pinned in CI; a coverage floor at 88% against
91.5% measured; macOS and Python 3.13 in the matrix; single-threaded numerics pinned in
every workflow; CI fails when a gated suite would skip silently; a `tests/release/` tier
that checks the loader against a published release archive.

## 1.3.3

- Accelerate ranked replay for weighted and fractional geometries and for
  source-specific exact-hit masks while preserving the original score arithmetic.
- Require seqtree 1.5.0 for native rank boundaries and control bins.

## 1.3.2

- Gate publication on the installed VDJmatch and VDJtools CLI workflows.
- Accelerate ranked neighborhood replay for unweighted native integer distances.
- Use seqtree 1.4.0 and VDJtools 5.9.3 or later.

## 1.3.1

- Add `vx-fixed-target` to score fixed target distance rectangles.
- Add `repertoire-exact --matcher vx` to apply the frozen human TRB score
  to observed and mock reference panels.
- Call the default annotation method the VDJmatch score in user-facing
  introductions. Existing vX command names, calibration identifiers,
  and score arithmetic are unchanged.

## 1.3.0

- Add vX paired-chain scoring from a fixed mouse reference ZIP, with
  exact-hit retention, peptide-withheld replay, and explicit abstention at
  tied target maxima.
- Fit strict ordered-null cutoffs and report the equivalent empirical
  E-value threshold. Bind paired vX E-value annotation to matching scores,
  reference, model, and exact-hit policy.
- Add fixed-catalogue motif ranking and paired assay scoring commands for
  reproducible research comparisons.
- Default ordinary human and mouse annotation to vX for single TRA,
  single TRB, paired-chain and mixed inputs. Use `--score-model kernel`
  for the previous scorer.
- To report calibrated calls, E-values and null-tail counts, supply a
  matching `--vx-null-dir` for every active primary locus. With no bank,
  vX reports ranked evidence.
- Report separate TRA and TRB evidence for paired queries, including
  unlinked reference chains. The paired result determines the primary call.
- Reduce catalogue preparation time by grouping reference rows before
  checking peptide–MHC compatibility.
- Document vX from input preparation through ranking and matched null
  calibration. Provide worked offline examples for ordinary annotation,
  custom references and benchmark exact-hit exclusion.
- Report exact, finite-population rediscovery probabilities for V-conditioned
  motifs at user-specified TCR sampling depths in `reference-profiles`.
  Use `motif-depth` to calculate the expected breadth of the observed V/core
  motif catalog at the same sampling depths without fitting parameters.

## 1.2.3

- Read compressed legacy and AIRR tables from role-specific VDJdb release ZIPs,
  preserving physical gzip filenames and rejecting ambiguous table copies.
- Require exact requested release tags, including dated and date-NOTE tags, and
  retain checksum validation before replacing a downloaded reference.
- Preserve compressed inputs when fetching historical Hugging Face references.
  Annotation defaults, reference curation, scoring formulas and model assets are unchanged.

## 1.2.2

- Use the automatic allocation-aware CPU budget across diagnostic CLI commands,
  including Pgen and reference scoring. Explicit budgets remain supported and
  nested numerical pools stay managed internally.
- Harmonize workflow artwork, navigation and skill references; correct stale
  serial-default guidance. Scoring formulas and model assets are unchanged.

## 1.2.1

- Add direct single/paired labeled references through `Annotator.from_labels` and
  `match --reference-format labels`, reusing existing readers and scorers. Retain
  exact hits by default; make exclusion explicitly evaluation/reliability-only.
- Accept `--reference` alongside `--vdjdb`, CSV VDJdb-format tables, explicit locus
  hints and standard paired junction column names. Preserve supplied query loci.

- Use the bounded automatic native budget in default `match` configurations,
  preserving explicit serial or positive user budgets.

- Coalesce complete-query candidate reductions in measured, bounded table batches,
  while retaining small native search/alias blocks and fixed scoring populations.

- Cap automatic native CPU budgets at 16 allocated CPUs; preserve larger explicit
  requests within the allocation and serial inner kernels in sample workers.

- Accept both setup test flags, reject unknown arguments before installation, and
  initialize shared runtime limits before test plugins in setup and CI.

- Initialize API numerical budgets before Polars, default Annotator searches to
  allocated CPUs, and resolve native batch budgets through VDJtools so outer
  sample workers cannot launch nested automatic search pools.

- Retain ARDA unknown-V repair proposals when the input J call is missing,
  preserving submitted calls, junctions, counts and batch annotation.

## [1.1.0] - 2026-11-01

- Add reference-mock repertoire enrichment with explicit matching, chain support,
  counting units, no-hit and unavailable-inference outputs.
- Support raw marginal-Pgen inputs and full-depth matched-clonotype discovery,
  Chao1 and Hill diversity through vdjtools APIs; bound Hill batches by supported depth.
- Add evidence reports showing all 200 recorded mock endpoints and their original
  empirical P and BH q values, plus an executable offline reporting notebook.
- Document current and explicit historical workflows; refine the algorithm overview
  and preserve receptor annotation defaults and the separate repertoire null contracts.

The current abundance workflow requires the additive vdjtools 5.6.0 APIs.

## Earlier 0.6.3 preparation

- Require seqtree 1.3.2, vdjtools 5.3.2 and optional arda-mapper 2.37.1.
- Resolve ordinary CLI and repertoire-library CPU budgets from the job allocation.
- Normalize cohort references once per invocation across TRA, TRB and paired batches.
- Preserve each repertoire's count aliases when counted and uncounted inputs share a cohort; omitted counts remain one observation.
- Validate and atomically publish precursor table downloads under resource-specific locks.
- Keep default gallery checks offline; scientific notebooks require `--scientific`.
- Correct installation, gene-conditioned control and example documentation.

Existing scoring defaults and scientific results are retained.

## [0.6.2] - 2026-10-21

### Fixed
- Resolve model-backed `_DV` dual-use V-gene spellings to the corresponding `/DV`
  allele before V-loop geometry lookup, retaining the submitted call and allele.

Scoring formulas, exact-hit behavior and the calibrated annotation default are unchanged.

## [Unreleased]

### Added
- **`reference-rule-scores --kernel-only --position-profile PROFILE.tsv`** — an opt-in
  per-position multiplier on CDR3 substitution costs, so a positional hypothesis (structural
  contact propensity, for instance) can be scored on the real one-vs-all retrieval metric instead
  of on a frozen candidate tensor. The profile is a TSV of `locus`, `side`, `offset`,
  `multiplier`, counted from the conserved Cys104 anchor (`cys`) and back from Phe/Trp118
  (`fw`), with the last declared offset as the pooled core. The two sides combine by `min`,
  the convention of `significance_weights` (`omega = 1 - max(p_same_V, p_same_J)`): either
  anchor's germline constraint holds a column down. The two counts converge once the junction
  is longer than the two declared depths. End-anchoring rather than tabulating `(length, position)` is
  what makes the file estimable and complete — valid human TRB carries 105,677 source records
  over 29 junction lengths, 12 of them under 30 records and 6 holding exactly one, so a
  per-length table would demand numbers no cohort supports and miss any length it did not
  enumerate. It is applied through the native
  `position_weights_by_length` table that `seqtree` 1.3.1 already carries, so there is no extra
  traversal, no rescoring layer and no native change. Multiplier `1` leaves a column unchanged and
  an all-ones profile reproduces the unweighted scores exactly. Only substitutions are scaled:
  gaps, V-loop offsets and stem offsets are not, and `distance_units` still reports the matrix
  maximum, so the radius and cutoff ladder keep their matrix-relative meaning while the per-column
  ceiling becomes `max(costs) * max(multiplier)`. Mean-one normalisation over scored positions
  preserves average nominal cost scaling, but nonuniform profiles can change neighbour identities
  even at mean one. The manifest records the profile hash
  and its per-locus multiplier range. The default is unchanged and carries no profile.
- **`load_compendium()` and `load_estimates()`** — the naive precursor frequencies other
  laboratories measured, and what this library predicts for the same epitopes. 147 published
  records from 14 studies tracing to **31 originating laboratories**, harmonized to cells per
  million of the *naive* compartment, human and mouse, CD4 and CD8. Both bootstrap from
  `isalgo/airr_benchmark` (`vdjmatch/precursor_freq/`) and cache beside the VDJdb releases, so an
  installed user can reproduce the validation without checking out the analysis repository. They
  stay two tables on purpose: one is what a laboratory counted, the other a mass under a generative
  model, and merging them would conflate a measurement with a prediction of it.
- **`docs/notebooks/precursor_compendium.py`** — a marimo notebook walking the comparison:
  prediction against measurement per epitope, the `Pgen` spectrum inside one cognate set, the ball
  census of uncatalogued neighbours, and the step from a mass to a number of cells. Install with
  `pip install 'vdjmatch[precursor,notebook]'`.
- **`docs/compendium.rst`** — why unseen *mass* converges where unseen *count* does not, what the
  ball overlap measures, and why a set total is the wrong functional.

### Fixed
- **`--selection auto` help quoted the superseded per-chain factors.** It named TRB 4.42 / TRA 1.05
  while `SELECTION_BY_CHAIN` has shipped **4.62 / 1.07** since 0.3.0, so the one place a user reads
  the constants off disagreed with the one place the code uses them.
- **`ALICE_Q`'s docstring quoted a retired comparison.** It put the model-free event ratio at a
  median 14.8x; against `union_mass` at radius 1 — the comparable quantity — that is **8.8x and
  9.9x** on two beta cohorts and **4.5x** on alpha, so beta is the same order as ALICE's 9.41 and
  alpha is not.
- **`test_cli_precursor_switches_source_for_non_human_organism` needed the network.** It exercised
  the source switch through `--vdjdb`, which downloads the database, so on a machine with no
  network it failed with `URLError` before reaching the switch it was testing. It now reads a
  sample path instead and is hermetic.

## [0.3.1] - 2026-08-18

### Fixed
- **`vdjmatch match` crashed on its own default flags.** `--asset full` fetches `vdjdb_full.txt`,
  which is one row per **complex** — the chains sit side by side in `cdr3.alpha`/`cdr3.beta` and
  there is no `gene` column — while `slim`/`default` are one row per chain. `schema.normalize()`
  assumed a single layout and filled the four missing columns with nulls "so downstream code can
  rely on the schema", so the whole table arrived with **every `cdr3`, `v`, `j` and `gene` null**:
  176,130 human records and 14,852 mouse ones, all unusable. The matcher then died inside seqtree
  with `TypeError: build(): incompatible function arguments ... Invoked with: [None]`, which names
  neither the asset nor the schema. The paired layout is now unpivoted back to one row per chain on
  load, so `--asset full` yields 286,013 usable records (29,670 alpha-only + 69,823 beta-only +
  93,260 paired, counted independently of the loader) and `complex_id` is synthesized VDJdb's own
  way — shared and non-zero across the two chains of a complex, `0` for a single-chain record — so
  `paired_only=True` works against `full` for the first time.

## [0.3.0] - 2026-08-18

### Added
- **`n_zero_pgen`** in the `precursor` output — junctions that pass the anchor check and still score
  `Pgen` **exactly zero**. Such a junction contributes nothing to any mass and raises nothing, so
  until now a cognate set could be quietly short. It is not rare: under the default `olga` model
  **5.7% of human TRA junctions in VDJdb** score zero, reaching **13.4%** for `YVLDHLIVV` and
  **15.5%** for `GLCTLVAML`. The CLI warns when the overall rate exceeds 1%.

### Fixed
- **`vdjmatch precursor` refuses a species/organism mismatch.** `--species MusMusculus` against the
  default `--organism human` used to run to completion and emit a plausible number for every group:
  a median **0.157x** of the right answer with an **11x spread across epitopes**, so the ranking was
  corrupted too and nothing in the output said so. Now an error naming the correct invocation.
- **`--organism mouse` selects `arda` automatically.** `olga` ships no mouse model, so the default
  source could only ever fail; there is nothing else the user could have meant.
- **`load_model`'s warning about `source="learned"` was stale and wrong.** It claimed 68 of 89 TRB V
  alleles have `P(V) = 0`; the current bundled set has **zero** such alleles, and `learned` loses
  fewer junctions than the default `olga` on both human loci. The docstring now describes what the
  three sets actually are — `olga` a bit-faithful import of OLGA's published models (defects
  included, hence the deletion-grid zeros), `learned` and `arda` refits from real 5'RACE reads, and
  `arda` the only set carrying mouse — and says which to prefer for a mass over a set.

### Changed
- `SELECTION_BY_CHAIN` refined to **TRB 4.62 / TRA 1.07** (was 4.42 / 1.05) after adding
  `airr_covid19_vacc` as a third cohort — TRB now rests on three independent cohorts (4.75, 4.92,
  3.79) and TRA on two (1.05, 1.09), with residual RMS 0.054 and 0.067 decades over n=777 and
  n=336. At matched depth the replication is 1.04x on both chains. The shift is inside the residual
  spread, so 0.2.0's constants were not wrong, just fitted on less data. Stale copies of the old
  values in `README.md` and `docs/cli.rst` corrected.

## [0.2.0] - 2026-08-17

### Added
- **`vdjmatch.precursor`** — T-cell precursor frequency for an epitope, moved here from
  `mhcmatch.precursor` (which now re-exports it) and given a CLI. Estimators: `event_ratio`
  (model-free, events over events), `observed_mass`, `coverage_corrected_mass`, `union_mass`,
  `shell_profile`, `motif_mass`, `unseen_junctions`, `cross_check`, `precursor_frequency`.
  Needs the new optional extra: `pip install 'vdjmatch[precursor]'`.
- **`union_mass` — the exact union of Hamming-`r` balls, without enumerating it.** The naive sum
  counts every ball member `cov(x)` times, so
  `m(union) = sum_a m(B_r(a)) - sum_{x: cov(x)>=2} (cov(x)-1) Pgen(x)`, exactly. No
  inclusion–exclusion, hence no truncation error — truncating I–E at pairs and triples is unsafe,
  a four-junction component has a non-empty four-way term. Only centres inside one connected
  component of the `2r` graph can contribute, and only their multiply-covered members need a `Pgen`
  call, so singleton components (41.8% of VDJdb human TRB junctions) cost nothing. Measured against
  the enumeration oracle at rel ~1e-15; 13–186x faster at `r=2`, and 20 s for NLVPMVATV's 13,338
  TRB junctions where enumeration needs 3.3M `Pgen` calls.
- **`closed_ball_mass` — closed-form ball mass at any radius**, by an alternating sum over
  wildcarded motifs against vdjtools' masked transfer-matrix DP:
  `m(B_r(a)) = sum_k (-1)^(r-k) C(L-k-1, r-k) sum_{|S|=k} m(W_S)`. 106 DP passes against 33,117
  enumerated sequences at `L=14, r=2`.
- **`unseen_junctions`** — the richness counterpart of the coverage correction: how many cognate
  junctions were never catalogued and how rare they are. Reported two ways, because they answer
  differently: the **ball census** (`n_unseen_ball`, finite and exact given the ball) and the
  **Horvitz–Thompson** extrapolation (`n_unseen_ht`, which diverges in the tail — `richness_reliable`
  flags when the rarest observed junction was captured too seldom for the count to mean anything).
  The *mass* converges either way; the *count* does not.
- `precursor_frequency` / `expected_cells` / `p_at_least` / `paired_frequency` — from a set of
  `Pgen` values to a frequency, an expected precursor count at `n_cells`, and `P(>=k precursors)`.
  `F(e)` answers "is there a precursor"; `p_ge_k` is what a detectable response actually needs.
- **`occupancy` — seen and unseen clonotype counts.** `S = sum_k alpha^k n_k`,
  `n_seen(N) = sum_k alpha^k n_k E_k[1 - exp(-N Pgen)]`, `n_unseen = S - n_seen`. Replaces the summed
  mass for anything count-shaped: under the size bias a set total has expectation
  `n * (sum pi^2) / F`, i.e. proportional to how many TCRs were catalogued, proportional to
  concentration, and *inversely* proportional to what it estimates. The occupancy form has no such
  term and **saturates** in depth. Validated out-of-sample with zero free parameters against how many
  distinct junctions real cohorts show — `airr_covid19` TRA observed/predicted median 1.015
  (IQR 0.93–1.10, n=168), TRB 2.043 (n=259), `airr_hip` TRB 1.510 (n=259).
- **`SELECTION_BY_CHAIN`** — measured per-chain depth factors, TRB 4.42 and TRA 1.05, fitted through
  the saturating curve. The two TRB cohorts agree at 4.75 and 3.79 despite differing in protocol and
  8.5x in depth. The chains do not share a value and a joint fit suits neither. Distinct from
  `ALICE_Q`, which scales a probability to a frequency rather than an observer's depth.
- `vdjmatch precursor` CLI, `--vdjdb` to run natively on the whole database, `--selection auto` for
  the measured constants.
- Registered the `slow` pytest marker that CI's `-m "not slow"` had been filtering on unregistered.

### Changed
- `shell_profile` obtains shells by **differencing unions** rather than enumerating them, so it has
  no memory ceiling: the `r=2` profile that cost ~9.9M materialised strings for 300 junctions is now
  `r+1` closed-form calls. It no longer takes `max_members`; that guard moved to `union_mass`, where
  it applies per connected component. Shell `n` is `None` when the union is too large to census —
  the masses never are.
- `seqtree>=0.7.0` (was `>=0.6.1`) for `neighbourhood` / `neighbourhood_union` / `union_size`.
- `__version__` now reads the installed distribution metadata instead of a hand-maintained literal,
  which had drifted (`0.1.0` in code against `0.1.2` in `pyproject.toml`).

## [0.1.2] - 2026-07-30

### Fixed
- **`cluster.overlap()` raised `SchemaError` whenever a query had zero fuzzy matches** —
  regression from 0.1.1's index-only hit rows: with no hits, `pl.DataFrame([], schema=[names])`
  has no data to infer a dtype from and defaulted `a_idx`/`b_idx` to `Null`, which then failed to
  join against the lookup frames' `Int64` idx columns. `hits` now declares an explicit
  `{name: dtype}` schema so the empty and non-empty paths agree. Added a regression test
  (`test_overlap_no_matches_returns_empty_not_schema_error`) — the prior release shipped without
  one, since the existing `test_overlap_within_drops_self` fixture always has at least one hit.

## [0.1.1] - 2026-07-30

### Fixed
- `cluster.overlap()` no longer copies full CDR3 strings into every hit row; hit rows are now
  built from indices only and expanded to `a_cdr3`/`b_cdr3` via a vectorized join afterward
  (same pattern as `match.engine.VdjdbIndex.annotate()`). Cuts peak memory on dense fuzzy-match
  results (e.g. BCR light-chain overlap queries against large reference sets).

### Changed
- Requires `seqtree>=0.6.1` (was `>=0.4.0`), which corrects the MJ `structural` matrix's A-N
  contact energy (`0.00` → `0.15`); scores from `structural()` change for sequences containing
  A, W, or B.

## [0.1.0] - prior release

- Initial PyPI release; requires `seqtree>=0.4.0`.
