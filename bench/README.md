# Archived benchmark protocols

This directory preserves earlier comparative protocols, control construction,
and figure recipes. Each recorded result belongs to its original data,
reference, scoring rule, and external tool version. The live manuscript
replay uses the released VDJmatch 1.3.1 commands `vdjmatch vx-fixed-target`
and `vdjmatch repertoire-exact --matcher vx` with the frozen inputs and
receipts described in the manuscript supplement. See the
[VDJmatch score formalism](../docs/vx-formalism.rst) and
[historical scoring comparisons](../docs/historical-comparisons.rst).

- **Rival comparisons.** [`compare.py`](compare.py) derives the rival
  evaluation rows and truth from available prediction IDs. Missing predictions
  can change the evaluated population, and duplicate keys overwrite scores. The live
  benchmark requires an independent truth inventory, a common set of
  query and pMHC keys, and explicit accounting for no hits and failed runs.
- **AIRR benchmark construction.** [`build_airr_benchmark.py`](build_airr_benchmark.py)
  pools species for some eligibility counts and assigns controls grouped by
  peptide the first recorded restriction. Its original TCRvdb export has
  two epitopes. The active evaluation uses all eight TCRvdb epitopes,
  retains observed full pMHC and applies the current receipt's
  species, locus, and source-record eligibility rules.
- **Holdouts and external tools.** [`holdout_eval.py`](holdout_eval.py) and
  [`holdout_paired.py`](holdout_paired.py) reuse computed search caches
  without binding them to raw input identities.
  [`holdout_controls.py`](holdout_controls.py) can reuse a historical
  Pgen bin bank. Several older clustering wrappers also require external
  tool environments and a manuscript-side `cluster_results` module.
  Reproduction of those results requires their archived inputs and
  runtime. The live replay rebuilds query-derived data from the
  pinned inputs.
- **Matrix figure.** [`scoring_analysis.py`](scoring_analysis.py) draws the
  historical comparison with means stored in the script. The live matrix
  figure uses the separately verified 1.3.1 metric exports.

The [comparison workflow](BENCHMARK.md) describes exporting notebook programs
and workers for the historical runtimes. Keep the source, input identities,
and receipts together when interpreting archived outputs.
