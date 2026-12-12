# Code review package — 12 December 2026

Read-only audit of snapshot `ca4deef` (and live tree parity for CLI wiring).
Implementation work should follow **HANDOFF.md**; do not treat this folder as runtime input.

| File | Contents |
|---|---|
| [FIXES.md](FIXES.md) | Fix dispositions, evidence and outstanding work for all 48 IDs |
| [ISSUES.md](ISSUES.md) | Ranked defects (code + docs + unreachable CLI) |
| [SUGGESTIONS.md](SUGGESTIONS.md) | Structure / flow optimizations |
| [HANDOFF.md](HANDOFF.md) | Phased fix-session plan |
| [CLI_REACHABILITY.md](CLI_REACHABILITY.md) | Top-down / bottom-up per-verb map |
| [FUNCTION_MONITOR.md](FUNCTION_MONITOR.md) | **248/248** function body checklist + counts |
| [cli-function-monitor.json](cli-function-monitor.json) | Machine-readable inventory + edges |

**Coverage anchors (agent store, not in-repo):** full-package 456-file ledger and docs 411/411 section concordance were produced in the review agent store; this package reconciles their CLI/docs/code conclusions for implementation.


## Completeness note

The first reachability pass (~30s) only body-read ~25 entrypoints. The full pass enumerated **50 modules / 248 functions / 10 138 call sites** and body-assessed **every** function (see `FUNCTION_MONITOR.md`).
