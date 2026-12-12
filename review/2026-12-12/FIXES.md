# Disposition of the 12 December review

The inventory describes the reviewed snapshot. This table records what the fix branch
changes and which findings still need work.

| ID | Disposition | Evidence |
|---|---|---|
| U1 | Removed retired registration | Fixed-scope Python handlers remain available to replay callers. |
| U2 | Removed retired registration | The registered reference-profiles command uses aggregate.fast_profiles.motif_discovery. The unregistered CLI implementation had no caller in the software, analysis recipes or manuscript and was removed. |
| U3 | Removed retired registration | The motif calculation and its direct callers remain. |
| U4 | Removed retired registration | Reference policy lives in `evalue.score_policy`. Historical Python imports and the directly callable handler remain supported. |
| U5 | Fixed | Removed the help branch for an unregistered alias. |
| U6 | Fixed | Thread-budget routing names registered commands. |
| U7 | Fixed | Evidence help exposes supported geometry choices. Removed unreachable parser branches for resolved V nearest and double CDR1/2. |
| U8 | Already resolved | The reviewed helper `_take_prepared` is absent from the branch. |
| U9 | Already resolved | The unregistered `competitive.motif_main` handler is absent. |
| U10 | Already resolved | The unused `rule_from_args` helper is absent. |
| U11 | Fixed | Annotation has its own parser and accepts the position-weighting option used by its scorer. |
| U12 | Fixed | Removed the unreachable annotate condition from Polars allocation. |
| U13 | Fixed | Cluster no longer parses irrelevant score-construction options. |
| U14 | Fixed | Removed the unused cohort option-group import. |
| U15 | Fixed | Removed the unused maxima wrapper. Tests exercise the ordinary neighbourhood collector. |
| U16 | Retained for replay | Published-method replay scripts consume the corrected distance blocks. Ordinary scoring still requests native-only blocks. |
| U17 | Fixed | Removed dead folds and unused locals. Ordinary TRB callers skip source-count aggregation. Replay callers retain it. `test_search_cost` compares target memberships on both paths. |
| U18 | Fixed | The repertoire report handler returns integer success. |
| U19 | Fixed | The structure handler initializes the optional events value for calls without a control. |
| U20 | Retained | Both nested reducers use the enclosing query block, indices and native buffers. Extraction would add argument plumbing. |
| F1 | Fixed | Seqtree 1.5.2 accepts explicit search penalties. All 576 cells of the native grid equal the integer geometry. Standard-residue similarities retain their previous values. The native A/C penalty is 1,453 centiunits, including the same ceiling for exchanges with padding. |
| F2 | Fixed | Regional penalties and floating-point geometry use the same Gram transform and cysteine ceiling. Regional costs retain their original units. `test_matrix_extras` checks the scaling. |
| F3 | Fixed | Fresh Pgen calculations default to inclusive Hamming one. Existing scored control inputs keep their declared class. Pgen CLI and repertoire tests cover native default and exact replay. |
| F4 | Fixed | Adaptive first-hit E uses the observed independent-chain control frequencies. Exact/exact exclusions are removed from the joint numerator. The new result exposes both marginal counts and denominators and leaves the adaptive P-value unavailable. Historical replay is explicit. |
| F5 | Fixed | First-hit reduction accepts two- and three-field scan records and still supports label filtering. |
| F6 | Resolved by naming the scorer | Stem4 uses its historical BLOSUM62 geometry. Its shared preset, help and kernel tests distinguish it from the deployed VDJAM scorer. |
| F7 | Fixed | Ordinary matching rebuilds the reference from source. Explicit index exports rebuild, hash and publish the requested bundle. The index and API tests cover repeat invocations. |
| F8 | Fixed | Shared calculations and paired ingestion live in library modules. A public annotation subprocess completes without importing any CLI module. Score manifests bind the moved implementation files. Historical replay can still intercept the CLI distance blocks. |
| F9 | Fixed | The germline model uses fixed population counts for both exact-hit policies. Weighted and unweighted prior regressions cover the invariant. |
| F10 | Fixed | The score CLI defaults to human receptors. Explicit species selections still select the corresponding model. |
| F11 | Fixed | The E-value CLI resolves its thread budget through the standard allocator, including automatic allocation at zero. |
| F12 | Already resolved on the parent | Commit `c2c5e17f` records the selected contact regions. `test_score_geometry_options` checks the receipt. Fixed-rectangle comparator weights serve a separate calculation. |
| F13 | Resolved by naming the scorer | Kernel streams consume the shared historical stem4 preset. Fixed-rule geometry follows its deployed table convention. |
| F14 | Fixed documentation | The runtime radius already uses the deployed distance unit. The stale example now gives 32,692.5 for 22.5 × 1,453. |
| D1 | Fixed | Current recipes use `bet`. |
| D2 | Fixed | Scoring guides link to `score-formalism` and `score-structure`. |
| D3 | Fixed | Null-bank annotation examples use `--score-null-dir`. |
| D4 | Fixed | Removed retired verbs and unavailable flags from current workflows. Parser parity tests cover runnable examples and help inventory. |
| D5 | Fixed | README uses the supported command for historical kernel evidence. |
| D6 | Fixed | Documented floors match the package metadata for seqtree and vdjtools. |
| D7 | Fixed | Notebook examples use the current model identity and arguments. Notebook requirements declare their optional dependencies. |
| D8 | Fixed | Current guides describe hit-list filtering with fixed model counts and identify the historical substitution-table choices. |
| R1 | Consolidated shared hashing | Repertoire and bet manifests share the file-digest helper. Per-command manifest contents and verification remain specific to their outputs. |
| R2 | Consolidated shared species mapping | The two-species VDJdb spelling map has one owner. Input-specific amino-acid validation and V repair remain with their consumers. |
| R3 | Fixed | Reference calls and neighbourhood kernel defaults share the stem4 geometry definition. |
| R4 | Fixed | Annotation and evidence register their supported arguments without cloning and rewriting argparse actions. |
| R5 | Already resolved | The deployed score-rule unit has one definition in `match.score_rule`. |
| R6 | Already resolved | Seven documentation notebooks link to the examples. The separately authored precursor tutorial has its own content. |

## Verification of the library move

Compared the CLI before and after the move using the bundled synthetic single-chain and
paired inputs. Fixed-target scoring, null-score calculation, calibrated calls, calibrated
single-chain annotation and paired annotation produced 17 byte-identical TSVs and the
same full score matrix. Producer hashes changed to identify the new source files.
The manifest regression checks their bytes, and the junction-prior test now exercises
the reported projection through the score binding.

## Gold verification

The candidate and pre-fix commit `b930c4f2` rebuilt the same gold cohorts from the
pinned raw assays, reference and junction-prior parameters. All 1,355,720 score
matrix entries matched exactly. Query axes, memberships, target axes, winner
tables and all 17 report tables also matched.

| Assay | Receptor view | Queries | Targets | Changed score entries |
|---|---|---:|---:|---:|
| TCRvdb | TRA | 2,636 | 8 | 0 |
| TCRvdb | TRB | 2,636 | 8 | 0 |
| TCRvdb | paired | 2,636 | 8 | 0 |
| Measured NLV | TRA | 144 | 2,773 | 0 |
| Measured NLV | TRB | 262 | 3,395 | 0 |
| ELA–LLL–LLW | TRB | 1,218 | 3 | 0 |

## Paired first-hit timing

On a 16-core host, the default adaptive scan and empirical reduction took 22.35 s
end to end for a seeded sample of 1,000 paired TCRvdb queries and 115,877 distinct
human reference pairs. For each chain, 10,000 distinct junctions were sampled
from the declared VDJdb-web AIRR Control files (735,393 eligible TRA junctions and
906,792 TRB). The sample seed was 20260722. Reading and preparing inputs took
0.84 s, batched search took 21.45 s and reducing the observed counts took 0.071 s.
All 1,000 queries had a first hit. The timing applies to these sample sizes and
the default five-edit scope.

## Fixed reference profiles for optional panel evidence

The previous implementation removed every reference carrying the query junction from the residue and V-gene profiles. Its V-gene vocabulary also depended on other queries in the same batch. The current implementation builds both profiles from the declared references once. The hit-list policy acts on eligible distance hits. The score manifest binds the profile implementation, reference vocabulary and withdrawal policy.

The matched replay used the three-target TRB mini-database, its 1,218 constructs, exact hits excluded from the distance hit list, the VDJAM pair-relative geometry and the same junction prior on both sides. Columns give the number correctly assigned for each epitope. All four runs decided every construct with zero ties. These are exposed-reference assignment diagnostics because the constructs contribute to the fixed profiles.

| Distance centring | Profile rule | ELA (898) | LLL (233) | LLW (87) | Total correct | Macro recall |
|---|---|---:|---:|---:|---:|---:|
| None | Historical withdrawal | 703 | 131 | 19 | 853 | 0.5212 |
| None | Fixed reference | 731 | 146 | 26 | 903 | 0.5798 |
| Standardised | Historical withdrawal | 549 | 142 | 34 | 725 | 0.5372 |
| Standardised | Fixed reference | 602 | 173 | 68 | 843 | 0.7315 |

The optional rule also ran on the 2,636 TCRvdb constructs against eight declared targets per view, retaining exact hits. AP and AUROC used the 2,376 definitive outcomes. The counts give target-level gains, ties and losses for the fixed profiles relative to the historical rule. Across 24 comparisons AP had 12 gains, zero ties and 12 losses. AUROC had 11 gains, zero ties and 13 losses.

| View | Metric | Historical macro | Fixed macro | Gains | Ties | Losses |
|---|---|---:|---:|---:|---:|---:|
| TRA | AP | 0.82842 | 0.82716 | 4 | 0 | 4 |
| TRB | AP | 0.77188 | 0.77214 | 4 | 0 | 4 |
| Paired | AP | 0.85931 | 0.85876 | 4 | 0 | 4 |
| TRA | AUROC | 0.80641 | 0.80595 | 3 | 0 | 5 |
| TRB | AUROC | 0.73737 | 0.73800 | 3 | 0 | 5 |
| Paired | AUROC | 0.82748 | 0.82693 | 5 | 0 | 3 |

With panel evidence off, a fresh Stratos replay reproduced the complete pre-change six matrices (1,355,720 scores), query tables, target axes, memberships and winner tables. The current primary co-staining operating point remains 837 of 1,218 correct. The manuscript’s archived scorer retains its independent 818 of 1,218 result. [Historical profile implementation](https://github.com/antigenomics/vdjmatch/blob/1a91f858cc207799ea0487f332ba077a3277a38d/src/vdjmatch/evalue/panel_evidence.py)
