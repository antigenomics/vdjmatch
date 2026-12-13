# Comparison workflow

The [current clustering comparison](README.md) runs in the analysis project.
For the earlier shortlist adapters, export the 36 notebook sources into a
temporary directory. Run from the repository root with the project environment
active and the original Git history available.

```sh
scratch=$(mktemp -d)
git archive 6a69e91d513ecdc104bc327306e485ac4a91252e bench/comparisons 'bench/*.py' | tar -x -C "$scratch"
cp bench/comparison_loader.py bench/_cluster_common.py "$scratch/bench/"
python "$scratch/bench/comparison_loader.py" "$scratch/runtime/bench"
```

The export writes the comparison programs. For the shortlist adapters,
set `MANUSCRIPT` to the manuscript checkout with its original Git history.
Retrieve the cohort helper from that checkout and expose it to Python.

```sh
git -C "$MANUSCRIPT" show 48c2ef11b3531ae9a36bb625b133bfbc0aa6f91e:benchmarks/scripts/cluster_results.py > "$scratch/runtime/bench/cluster_results.py"
export PYTHONPATH="$scratch/runtime/bench${PYTHONPATH:+:$PYTHONPATH}"
python -c 'import _cluster_common as c; print(c.CR.score_labels.__name__)'
```

The original helper depends on the corresponding research environment.
The notebooks record the external tools. Install licensed dependencies separately in the authorized
environment. Keep temporary runtimes out of version control.
