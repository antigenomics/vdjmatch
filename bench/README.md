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
