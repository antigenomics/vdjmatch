# Reconciled issues — code, CLI reachability, docs

Authority for the fix session. Snapshot reviewed: `ca4deef`. Live CLI wiring matches.

Severities: **P0** silent wrong / broken user path · **P1** contract / dead API · **P2** maintainability · **P3** polish.

---

## A. Unreachable CLI (this pass)

| ID | Issue | Evidence | Why unreachable |
|---|---|---|---|
| **U1** | `fixed_scope.register` (`fixed-scope` / `trained-score`) never wired | No import from `__main__` | Orphan module; ghosts remain in thread-budget set |
| **U2** | `motif_depth.register` (`motif-depth`) never wired | Docs still document verb | Orphan; `reference-profiles --motif-depth` uses different API |
| **U3** | `motifs.register` (`motif-evidence`) never wired | Tests may call `main` | Orphan module |
| **U4** | `score_policy.register` never wired | Helpers live | Verb dead; `apply_reference_policy` / `FAST_ROUTES` used |
| **U5** | `__main__` `neighbours` help `elif` | Only `annotate`/`evidence` registered | Branch never executes |
| **U6** | Ghost cmd names in thread/`evidence_commands` sets | `historical-density`, `scoring-audit`, `motif-position`, `fixed-scope`, `trained-score`, `neighbours`, `score-policy` | Never parseable; confuse maintenance |
| **U7** | Neighbours-only flags | `--resolved-v-nearest`, `double-cdr12` | Gated on `name=='neighbours'` |
| **U8** | `historical._take_prepared` | Definition only (+ test) | No production caller |
| **U9** | `competitive.motif_main` | No parser | Dead handler beside live verbs |
| **U10** | `rule_options.rule_from_args` | No callers | Dead API |
| **U11** | Annotate advanced flags from neighbours reuse | `_cmd_annotate` / score_profile rejects | Advertised then fails |
| **U12** | Tautology `(cmd=='annotate' and cmd in evidence_commands)` | Always false | Dead Polars thread special-case |
| **U13** | `cluster.add_rule_options` unused by body | Options no-ops | Misleading CLI |
| **U14** | `cohort.add_rule_options` import unused | F401 | Dead import |

---

## B. Correctness / policy (package)

| ID | Issue | Where |
|---|---|---|
| **F1** | Native `load_vdjam()` lacks cysteine ceiling; geometry uses ceilinged unit **1453** (padding path still exposes **1885**) | `match/scoring.py`, `api`, `scope`, search |
| **F2** | `regions.vdjam_penalties()` also skips cysteine | `match/regions.py` |
| **F3** | `compute_pgen` / CLI pgen default **mismatches=0**; author rule Hamming-1 | `evalue/mock_reference.py`, `cli/pgen.py`, repertoire |
| **F4** | Paired first-hit legacy E = rule-of-three product | `evalue/paired.py` |
| **F5** | `first_hit.pvalue` unpack-crashes on 3-tuples | `evalue/first_hit.py` |
| **F6** | `reference_calls` stem4 hardcodes `blosum62` vs vdjam prose | `cli/reference_calls.py` |
| **F7** | Cross-run computed index cache (`load_or_build_index`) | `db/index.py` — author policy |
| **F8** | Library → CLI layering inversion | runners / `reference.py` import `cli.*` |
| **F9** | `germline_prior(exclude_exact=True)` punctures populations | `match/historical.py` |
| **F10** | `score` default `--species mouse` | `cli/score.py` |
| **F11** | `evalue --threads 0` not via `cpu_budget` | `cli/evalue.py` |
| **F12** | Region-weight receipt ≠ `REGION_WEIGHTS` | `cli/score.py` |
| **F13** | Kernel stream default matrix `blosum62` vs rules requiring vdjam | `evalue/reference_rule_bank.py` |
| **F14** | `reference-radius` fallback still **22.5×1885** | `cli/radius.py` / related |

---

## C. Docs ↔ code (README / docs / skills)

| ID | Issue |
|---|---|
| **D1** | `repertoire-enrichment` documented → live verb **`bet`** |
| **D2** | Links to `vx-formalism` / `vx-structure` → live **`score-formalism` / `score-structure`** |
| **D3** | `--vx-null-dir` → **`--score-null-dir`** |
| **D4** | `neighbours` / `motif-depth` / `--geometry-extra` documented but unwired/absent |
| **D5** | README `--score-model kernel` does not exist |
| **D6** | Stale floors `seqtree>=1.3.2` / `vdjtools>=5.9.2` vs pyproject **1.5.1 / 5.9.3** |
| **D7** | Notebooks assert `score_models==["vx"]` / teach `[bench]` / `--vx-null-dir` |
| **D8** | “Puncture” wording vs hit-list-only; clipped still readable as live choice |

Docs section coverage for the concordance pass: **411/411** headings (see agent-store docs coverage if needed).

---

## D. Redundancy (still open)

| ID | Cluster |
|---|---|
| **R1** | Freeze/sha256/manifest scaffolds across bet / repertoire_* / structure / coverage |
| **R2** | Species maps / AA regex / V-key impute micro-copies package-wide |
| **R3** | `_stem4` ↔ neighbours kernel geometry clone |
| **R4** | Annotate ↔ evidence dual surface (parser clone + override) |
| **R5** | `DEPLOYED_UNIT=4` triplicated (dead copies) |
| **R6** | Byte-identical notebooks examples ↔ docs/notebooks |

---

## Priority order to clear

1. **U1–U14 + D4** — delete or wire unreachable CLI; purge ghosts (unblocks honest docs)  
2. **F1–F2, F14** — one VDJAM unit with cysteine  
3. **F3** — Pgen mismatches=1 defaults  
4. **F4–F5** — E-value crashes / mis-calibration  
5. **D1–D7** — README/skills/cli.rst/notebooks  
6. **F8–F13, R1–R6** — layering, receipts, scaffolds
