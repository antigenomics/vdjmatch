# Rival adapters

What remains here is the code that reproduces the comparator rows the paper reports:
`giana_cluster.py`, `ismart_cluster.py`, `clustcr_cluster.py` and `deeptcr_cluster.py`,
with the shared partition metrics (`metrics.py`, `cluster_metrics.py`,
`_cluster_common.py`) and the loaders they need. The analysis repository ships no rival
adapters, so these are the only path from a published tool back to its recorded table.
`EXTERNAL_TOOLS.md` records where each external tool comes from and at what version.

Not shipped: `bench/` is in neither the wheel nor the sdist.

**Removed 3 December 2026.** 101 further files — 36 comparison notebooks, the 15 holdout
scripts whose design the author's evaluation decision superseded, the `hardcase_prior*`
iterations, and the rest of the search scratch. The author's own 1.3.1 audit recorded
that none of them produces an active manuscript table. They are in git history at
`6a69e91d`; `git show 6a69e91d:bench/<name>` reads one back.
