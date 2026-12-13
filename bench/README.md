# Historical comparator adapters

The active whole-catalogue comparison uses the analysis project's
`analysis/run_analysis.sh clustering` stage and `analysis/scripts/rival_cluster.py`.
The adapters here preserve the earlier shortlist comparison. They require the
historical manuscript helper `cluster_results` and notebook sources. Recover
the original comparison tree with `git show 6a69e91d:bench/<path>`.

`EXTERNAL_TOOLS.md` records the historical tool environments. The wheel and
source distribution exclude this directory.

## Historical codon-step retrieval costs

`python3 bench/audit_codon_costs.py path/to/retrieval-costs.tsv` checks all
400 cells of the supplementary `vdjamr` column against the standard genetic
code and prints the number of unordered amino-acid pairs at each exact cost.
It requires Python 3.10 or later and uses the standard library.
The [historical generator](https://github.com/antigenomics/vdjmatch/blob/2299423eb52a5a873843e06566f082edb9684f0b/bench/loo_vdjam.py)
defines the original `codon_dissim` comparator.

## `speed.py` — where the time goes in the CLI

An analysis is a sequence of CLI calls, so "the analysis takes an hour" is always a
statement about some verb at some input size. `speed.py` times each verb a user runs at
two sizes and splits the wall time into `fixed + marginal * n`. The split is the point: a
verb that is nearly all `fixed` is paying to load a reference, and sampling less will not
help it; a verb that is nearly all `marginal` is doing per-item work, and that is where
batching pays.

```
python bench/speed.py --sizes 200 1600 --output bench/out/speed.tsv
```

Each run writes fresh inputs in a new directory below `--work` and uses the
pinned VDJdb release unless you pass `--vdjdb`. Selecting `--only cluster`
also prepares its cohort and distance edges. Only the requested steps enter the
TSV. For distance and clustering, `size` counts actual cohort rows. The
fixed/marginal estimate requires two distinct observed sizes. Peak resident
memory is measured per command in MiB on macOS and Linux. No scientific assay is recomputed.
