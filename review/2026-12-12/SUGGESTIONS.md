# Suggestions — structure, flow, optimizations

Derived from top-down/bottom-up CLI review + package concordance. Prefer deletions and shared helpers over new frameworks.

---

## 1. CLI surface hygiene (highest leverage)

1. **Purge ghost command names** from `__main__.py` thread-budget / `evidence_commands` sets; delete the dead `neighbours` help branch (**U5–U6**).  
2. **Wire or attic** unregistered modules (**U1–U4**): either `register(sub)` from `build_parser`, or move `register`/`main` to tests-only / delete verbs from docs. Keep live helpers (`assayed_targets`, `apply_reference_policy`).  
3. **Split annotate vs evidence parsers** (**U11, R4**): stop `register_neighbours(name=annotate)` + override; ship a thin annotate CLI that only accepts options `annotate_repertoires` honors.  
4. **Delete dead handlers:** `motif_main`, `rule_from_args`, `_take_prepared` (or keep test-only behind `tests/`).  
5. **Drop no-op options:** `cluster.add_rule_options` if unused; cohort unused import.

---

## 2. Flow / structure

| Area | Suggestion |
|---|---|
| `match` / `first-hit` / `database-evidence` | Shared ingest → index → optional control prelude |
| `update` / `index` | One `ensure_reference` helper |
| `bet` null modes | Explicit subparsers (`bet reference-null` vs `bet mock`) instead of option combinations that raise |
| `database-evidence` | Mutually exclusive control vs null-sample parsers |
| `score.py` (1.4k LOC) | Split rule resolve / catalogue / export; leave `main` thin |
| `reference-diagnostics` | Explicit composite verb, not mutating structure’s parser |
| Freeze/manifest | One `cli/_scaffold.py` (freeze, overwrite guard, software block, stage timer) — **R1** |
| Species / AA / V-key | One codec + `io.columns` predicates + geometry helper — **R2** |
| stem4 geometry | Share with neighbours — **R3** |

---

## 3. Scoring / policy optimizations (correctness first)

1. Single cysteine-aware VDJAM loader for search **and** geometry (**F1–F2**).  
2. Default Pgen `mismatches=1` end-to-end (**F3**); document historical `0`.  
3. Radius fallbacks use **1453** scale, never 1885 (**F14**).  
4. Receipts emit actual `REGION_WEIGHTS` / resolved rule (**F12**).  
5. Invert layering: move helpers out of `cli/` so library does not import CLI (**F8**).

---

## 4. Docs / CI guardrails

1. **Command glossary CI:** every `vdjmatch <verb>` in README/docs/skills/notebooks ⊆ `build_parser().choices`.  
2. **Internal link checker:** ban `vx-formalism` / `vx-structure` / `vx-null-dir` / `repertoire-enrichment`.  
3. **Option consumption test:** each `add_argument` dest is read by that verb’s handler (allowlist `vars(args)` manifests).  
4. Sync `examples/*.ipynb` ↔ `docs/notebooks` from one source (**R6**).  
5. One vocabulary: “VDJmatch score” publicly; `vx` only in frozen receipt fields.

---

## 5. What not to optimize in the fix session

- Rival retuning / gold-tier threshold search  
- Rewriting scientific kernels for style alone  
- Whole-package “20% LOC deletion” by collapsing thin CLI wrappers that correctly call libraries — target **unreachable + scaffold clones**, not every verb file
