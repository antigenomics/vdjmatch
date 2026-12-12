# CLI reachability — top-down and bottom-up

**Trees:** snapshot `/Users/mikesh/vdjmatch-review-snapshot` @ `ca4deef` ≡ live CLI wiring (same 44-ish verb set).  
**Dispatch:** `cli/__main__.py` `main` → `parse_args` → `a.func(a)`.

## Top-down (from `build_parser`)

### Wired entry points

| Kind | How | Verbs / modules |
|---|---|---|
| Direct in `__main__` | `add_parser` | `update`, `index`, `match`, `precursor` |
| `register_neighbours` | called twice with explicit names | **`annotate`**, **`evidence`** (default name `neighbours` **never** used) |
| `from .X import register; register(sub)` | 36 modules | see verb table below |
| Secondary | `competitive.register` → `score_targets.register` | **`score-targets`**, plus `paired-assay-score`, `mouse-paired-rank` |
| Composite | `diagnostics.register` mutates structure parser | **`reference-diagnostics`** |

**Effective user-facing verbs (44 including annotate/evidence):**  
`annotate`, `apply-call-calibration`, `background`, `bet`, `blast`, `calibrate-calls`, `calibrate-ordered-calls`, `cluster`, `cohort`, `database-evidence`, `dist`, `evalue`, `evidence`, `first-hit`, `graph-noise`, `index`, `match`, `matrix-scale`, `mouse-paired-rank`, `paired-assay-score`, `paired-evidence-order`, `paired-labels`, `paired-score`, `pgen`, `precursor`, `prepare-control`, `reference-calls`, `reference-coverage`, `reference-density`, `reference-diagnostics`, `reference-pairing`, `reference-profiles`, `reference-radius`, `reference-rule-scores`, `reference-support`, `repertoire-exact`, `repertoire-report`, `repertoire-tcrnet`, `score`, `score-confusion`, `score-targets`, `search`, `update`, (+ structure’s `reference-structure` via `structure.register`).

### Unreachable `register()` (bottom of call graph never linked)

| Module | Would-be verb(s) | Why unreachable |
|---|---|---|
| `fixed_scope.py` | `fixed-scope`, `trained-score` | Never imported from `__main__` or any wired register |
| `motif_depth.py` | `motif-depth` | Never imported; docs still describe it |
| `motifs.py` | `motif-evidence` | Never imported; tests may call `main` directly |
| `score_policy.py` | `score-policy` | `register()` never called; **helpers** `apply_reference_policy` / `FAST_ROUTES` are live via `reference_rule_scores` |

### Ghost names (appear in `__main__` sets, not parseable)

Present in thread-budget / `evidence_commands` collections but **no** `add_parser`:

- `neighbours` (help `elif` also dead — see below)
- `historical-density`, `scoring-audit`, `motif-position`
- `fixed-scope`, `trained-score`
- `score-policy` listed in `evidence_commands` without a verb

`reference-diagnostics` **is** live (via diagnostics).

---

## Bottom-up (dead functions / branches)

| Symbol | Location | Why unreachable in production |
|---|---|---|
| `historical._take_prepared` | `historical.py` | Defined; **no non-test caller** (only unit test). `assayed_targets` is live. |
| `competitive.motif_main` | `competitive.py` | No `add_parser` / `set_defaults(func=motif_main)` |
| `rule_options.rule_from_args` | `rule_options.py` | No callers anywhere in package |
| `neighbours` help branch | `__main__.py` `choice.dest == "neighbours"` | Only `evidence`/`annotate` registered |
| Neighbours-only flags | `--resolved-v-nearest`, `v-regions=double-cdr12` | Gated on `name=='neighbours'` |
| Annotate “advanced” neighbours flags | annotate parser reuse | `_cmd_annotate` / `score_profile` rejects non-default scorer geometry — UX-dead |
| Tautology | `(a.cmd == 'annotate' and a.cmd in evidence_commands)` | `annotate` ∉ `evidence_commands` → always false |
| `cohort.add_rule_options` import | `cohort.py` | Imported, never called (`# noqa: F401` style debt) |
| `cluster.add_rule_options` | `cluster.py` | Options attached; **clustering body never reads** score-matrix/regions |

### Module import closure (reachable helpers without their own verb)

Still imported from wired paths (not dead modules):  
`historical` (assayed_targets), `combined`, `equal_tail`, `control_calibration`, `epitope`, `rule_options`, `repertoire_reference`, `score_policy` (helpers only).

Truly **never imported** from entry closure: `fixed_scope`, `motif_depth`, `motifs`.

---

## Per-verb flow (compact)

| Verb | Entry → handler | Flow outline | Local dead / smell |
|---|---|---|---|
| update / index | `__main__` | fetch/pin → prepare index+profiles | share helper |
| match | `__main__._cmd_match` | Params → index → controls → per-sample annotate → manifest | oversized inline |
| precursor | `__main__` | organism guard → summarise | — |
| annotate | neighbours.register then **func override** `_cmd_annotate` | `annotate_repertoires` | parser cloned from neighbours |
| evidence | neighbours.register → `neighbours.main` | load → geometry → grouped search → export | neighbours-only flags dead |
| score-targets | competitive → score_targets.main | NPZ → fixed_target_scores | — |
| mouse-paired-rank | competitive.mouse_paired_main | temp → score.main → rank | motif_main sibling dead |
| bet | bet.main | null=reference → repertoire_reference; else mock Pgen | mode-specific options raise |
| reference-diagnostics | diagnostics → structure+coverage | requires control | parser mutation |
| … | (remaining verbs: register→main straight-line) | ingest → compute → write+manifest | freeze/manifest scaffold dup |

Full structural table: review agent note `cli-verb-structural-review.md` (store); this file is the in-repo authority for reachability.

---

## Counts

| Metric | N |
|---|---:|
| CLI `.py` files | 50 |
| Modules with `register()` | 41 |
| `register()` wired from `__main__` | 36 |
| Secondary wired (`score_targets`) | 1 |
| Unreachable entire `register()` | 4 modules |
| Never-imported modules | 3 (`fixed_scope`, `motif_depth`, `motifs`) |
| Dead production functions (named) | ≥4 (`_take_prepared`, `motif_main`, `rule_from_args`, …) |
| Ghost cmd strings in `__main__` | ≥6 |
