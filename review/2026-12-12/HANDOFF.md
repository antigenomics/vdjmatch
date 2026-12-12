# Handoff — fix session from reconciled review

This is the original implementation plan. The [disposition and verification record](FIXES.md) covers all 48 findings. [PR #91](https://github.com/antigenomics/vdjmatch/pull/91) integrated the fixes on master. [PR #92](https://github.com/antigenomics/vdjmatch/pull/92) reconciled the scoring and reproduction documentation, and [PR #93](https://github.com/antigenomics/vdjmatch/pull/93) corrected the distance command's supported matrix choices.

**Read first:** [ISSUES.md](ISSUES.md), [CLI_REACHABILITY.md](CLI_REACHABILITY.md), [SUGGESTIONS.md](SUGGESTIONS.md).  
**Work tree:** live `~/vcs/code/vdjmatch` (this package lives under `review/2026-12-12/`).  
**Do not** edit `/Users/mikesh/vdjmatch-review-snapshot`.

**Goal:** Clear P0/P1 unreachable CLI + scoring unit + docs breaks; land scaffold hygiene; green `pytest -m "not slow"` and Sphinx `-W`. Gold re-verify if F1 changes search/score coupling.

---

## Phase 0 — baseline

```bash
cd ~/vcs/code/vdjmatch
git checkout -b cursor/review-fixes-6dc5   # or continue an existing fix branch
.venv/bin/python - <<'PY'
from vdjmatch.cli.__main__ import build_parser
print(sorted(build_parser()._subparsers._group_actions[0].choices))
PY
.venv/bin/python -m pytest -m "not slow" -q
```

---

## Phase 0b — completeness gate

Confirm `review/2026-12-12/FUNCTION_MONITOR.md` still shows **248/248** before claiming the CLI is fully mapped. Package-wide (match/evalue/…) is **out of scope** for that monitor unless a later pass extends it (151 modules / 943 functions).

## Phase 1 — unreachable CLI (U1–U20)

For each of `fixed_scope`, `motif_depth`, `motifs`, `score_policy.register`:

- **Prefer:** remove verb from docs; keep helpers; delete or quarantine `register`/`main` if unused outside tests.  
- **Or:** explicitly `register(sub)` in `__main__` and add a smoke test.

Also:

- Purge ghost names + dead `neighbours` help branch in `__main__`  
- Delete `motif_main`, `rule_from_args`, `_take_prepared` (keep test double if needed)  
- Remove cluster/cohort dead rule-option wiring  
- Fix annotate parser: thin surface or stop advertising advanced neighbours flags  

**Exit:** `build_parser().choices` == documented verbs; no ghost strings in thread sets.

---

## Phase 2 — scoring unit (F1, F2, F14)

1. Cysteine ceiling on `load_vdjam()` and `regions.vdjam_penalties()`.  
2. Pin unit test: Cys exchange == geometry **1453**.  
3. Fix radius fallback 22.5×1453.  

**Exit:** one deployed VDJAM unit on search and score paths.

---

## Phase 3 — Pgen + E-value (F3–F5)

1. Default `mismatches=1` in `compute_pgen` + CLI.  
2. Fix paired rule-of-three product / first_hit 3-tuples.  
3. Update tests that assert mismatches=0.

---

## Phase 4 — docs concordance (D1–D8)

Follow the same edits as the docs handoff:

- `bet` not `repertoire-enrichment`  
- `score-formalism` / `score-structure` links  
- `--score-null-dir`  
- floors 1.5.1 / 5.9.3  
- notebook argv + `score_models`  
- remove geometry-extra / motif-depth docs unless wired in Phase 1  

Optional CI: verb glossary + banned stale tokens.

---

## Phase 5 — scaffolds + receipts (R1–R4, F10–F12)

1. Extract `_scaffold` / species / AA helpers; migrate bet/repertoire_*/structure.  
2. Share stem4 geometry with neighbours.  
3. Species default human on `score`; threads via `cpu_budget` on `evalue`.  
4. Receipts = actual region weights / matrix.

---

## Phase 6 — layering / exclusion (F8, F9)

1. Move CLI helpers used by library into non-cli modules.  
2. Hit-list-only germline path; fix “puncture” docs.

---

## Phase 7 — gate

```bash
.venv/bin/python -m pytest -m "not slow" -q
.venv/bin/python -m sphinx -W --keep-going -b html docs docs/_build/html
rg -n 'repertoire-enrichment|vx-formalism|vx-null-dir|geometry-extra' README.md docs skills examples || true
```

Gold (if F1 landed): TCRvdb, measured NLV, ELA–LLL–LLW per AGENTS.md — record outcomes; never publish a weakened standing number.

Update CHANGELOG for user-visible verb/default/doc URL changes.

---

## Acceptance

- [ ] U1–U14 closed (wire or delete; ghosts gone)  
- [ ] F1–F5, F10–F12, F14 closed  
- [ ] D1–D7 closed  
- [ ] Suite + Sphinx green  
- [ ] `review/2026-12-12/ISSUES.md` IDs referenced in PR body as done/deferred  

## Do not

- Stop after docs-only edits while unreachable verbs remain  
- Retune scientific radii for benchmark gain here  
- Force-add `*_local.md` / AGENTS.md
