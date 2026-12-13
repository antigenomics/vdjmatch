Release notes
=============

Unreleased
----------

Use ``vdjmatch dist`` with a single table to search within it. Keep ties
with ``--nearest``, omit the query row with ``--exclude-self`` and retain
misses with ``--keep-unmatched``. The new ``vdjmatch summarize`` command
counts overlapping matches once per group and sample. See :doc:`distances`
for a worked example using both commands and their Python equivalents.

Templated V positions now use BLOSUM62 penalties scaled to the junction
ceiling. Human TRB retention uses the first allele per gene. Mouse TRB
weighting uses positional informativeness alone. Rebuild calibration
banks after upgrading. Tied maxima contribute to the null tail, while
tied queries abstain from calls.

See :doc:`tutorial` for reference filters and :doc:`examples` for inferred
V calls. Edit search accepts ``--soft-v`` and ``--no-soft-v``.
The :doc:`pgen` command uses the bundled raw model unless given a path.

1.7.2
-----

Annotation now leaves default selection to the same scoring function as
``vdjmatch score``. The cohort command reads reference keys directly from
the scoring module. The scoring formula and output formats are unchanged.
The package description links to the full-size workflow diagram.

1.7.1
-----

The README and documentation homepage show the workflow from junction
and V-region distances to inverse-rank evidence and repertoire enrichment.

1.7.0
-----

VDJmatch requires VDJtools 5.10.0 or later. VDJtools calls seqtree directly
for fuzzy overlap and TCRnet, removing the circular dependency. Existing
VDJmatch overlap and finite-control E-value entry points remain available.

Native VDJAM scoring uses the bundled junction counts by default. Rebuild
null banks with the same scoring rule and reference as the queries.
See :doc:`score-formalism` for the decision rule and
`the changelog <https://github.com/antigenomics/vdjmatch/blob/master/CHANGELOG.md>`_
for the intervening releases.

1.3.0
-----

Paired VDJmatch scoring exports unique target winners from a pinned mouse
catalogue. Ordered-null calibration gives an empirical E threshold and a
separate confidence bound. The paired E-value command checks that query and
null scores used matching policies, including exact-hit retention. Fixed
motif and peptide-withheld replays support reproducible evaluation.
Ordinary human and mouse annotation defaults to VDJmatch for single TRA,
single TRB, paired-chain and mixed inputs. Annotation reports ranked
evidence without a bank. Supply a matched null bank for every active
primary locus for calibrated calls, E-values and null-tail counts.
Paired queries also receive separate TRA and TRB rankings using unlinked
reference chains. The paired result determines the primary call.
Compatible custom tables with peptide–MHC targets support ranked VDJmatch evidence.
Calibrated annotation requires the reference ZIP used to fit the bank.
See :doc:`score-formalism`.

1.2.4
-----

Equal-tail calibration pins the VDJdb loader. Paired score reduction verifies
that the selection and optional peptide-withheld calls tables match their
producer manifests. See :doc:`selection-information` for migration guidance.

1.2.0
-----

Matrix derivation is provided as research scripts in the companion analysis
repository; its unused installed CLI commands have been removed. Experimental
bundles are API-only. Annotation defaults and the vdjtools 5.6.0 runtime floor
are unchanged. The origin-aware statistical derivation is documented separately.

1.1.0
-----

Reference-mock repertoire inference retains the selected matching predicate,
chain rule, counting unit and declared test family. Raw marginal-Pgen inputs
support full-depth mean discoverable matched clonotype richness, with separate
source-count, read, Chao1 and Hill endpoints. The calculations reuse vdjtools
5.6.0 APIs; Hill batches stop at their supported depth. Receptor annotation
defaults remain unchanged, and historical probability/null workflows stay explicit.
See :doc:`repertoire-method` for the complete algorithm and units.

The report CLI and offline repertoire-evidence notebook show all 200 recorded
mock endpoints without recomputing inference. README and manuscript overviews
distinguish receptor specificity evidence from repertoire enrichment.

1.0.0
-----

Requires seqtree 1.3.2, vdjtools 5.4.0 and optional arda-mapper 2.38.2.
Ordinary commands and repertoire annotation resolve their default CPU budget
from the job allocation; ``--threads 1`` selects serial operation. Reference
normalization is shared across cohort populations. Precursor downloads use
validated resource-specific atomic publication. Offline gallery checks exclude
scientific notebooks unless explicitly requested with ``--scientific``.
Bundled model provenance follows the installed canonical families: ``isalgo``
(current gene-level fits, including compatibility aliases ``learned``/``arda``)
and ``olga-legacy`` (compatibility alias ``olga``). Historical learned/ARDA
calibrations require their original pinned weights. Scoring defaults and accepted
scientific results are preserved. The optional mouse TRA historical all-valid
operating-point recommendation is now 0.17: nominal source-pooled 1% calibration,
with all six previously accepted correct reference calls retained. Its complete
panel counts and binding are linked from :doc:`cli`; it is not a global cutoff
for curated or new reference builds.

0.6.2
-----

Resolve model-backed dual-use ``_DV`` V-gene aliases to their ``/DV`` alleles
while preserving submitted calls and scoring geometry.

0.6.1
-----

Fix the public Python annotation API's import order so a fresh process can set
its Polars thread budget before importing the table runtime. The legacy
``runner.annotate_sample`` export remains available through a lazy import.
No environment-variable workaround is required for a fresh API call.
The curated reference default, scoring formula and manuscript results are unchanged.

0.6.0
-----

``annotate`` and ``annotate_repertoires`` now default to the source-curated
``curated-benchmark`` reference population used by the manuscript primary view.
``--reference-population all-valid`` retains the accepted all-valid baseline.
Exact hits remain available in ordinary annotation; ``--exclude-exact`` filters
hits only, with fixed reference models. The stem4 formula and kernel parameters
are unchanged. Existing all-valid curves and intervals retain their source labels.

Requires released ``seqtree>=1.3.1`` and ``vdjtools>=5.2.2``. Adds the explicit
``reference-rule-scores --kernel-only --v-model-policy resolved-first`` repair
for the mouse TRA model-extension regression, plus a separate ``paired-score``
continuous-score diagnostic. Neither experimental scoring policy replaces the
annotation scorer or inherits another selection procedure's calibration.
CLI help, README, agent skill and offline notebook examples describe the same
reference choices. Mismatch-based search remains available for large datasets.

0.5.0
-----

Requires released ``seqtree>=1.2.0`` and ``vdjtools>=5.2.0``; the optional
NDN geometry requires ``arda-mapper>=2.36.2``. CI verifies the released native
capabilities without substituting a Git checkout.

Adds durable native reference indexes, fresh reference profiles, conditional
motif and graph diagnostics, all-label rule/scorer retrieval, class-group
summaries and empirical epitope bootstrap exports. Searches retain fixed
reference models; benchmark exact exclusion filters matching hits only.

Paired label assignment is available separately from any-call detection:
linked maximum labels take priority, with marginal-union fallback when linked
support is absent. Ties, ambiguity and unsupported queries remain explicit.
Streaming reductions and compressed evidence exports reduce memory use.
Annotation no longer prepares unused reference profile sidecars before scoring.

The annotation default remains targeted stem4. Experimental score policies and
component tails do not establish calibrated final selected-label confidence.

0.4.0
-----

Targeted annotation and retained alternatives
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

``vdjmatch annotate`` and ``annotate_repertoires`` accept single-chain AIRR,
paired long/wide AIRR, simple V/J/junction tables, directories and path metadata.
The targeted stem4 kernel is the annotation default; ``historical-density``
retains the original scorer. Advanced kernel reducers, matrix/profile options
and fixed ``--geometry-extra`` recipes remain available. Output preserves sample
and source identities, missing support, contradictory labels and separate paired
linked/marginal evidence. V similarities are prepared once per invocation and
mixed cohorts share marginal population searches. Native searches respect the
explicit thread budget; serial/parallel outputs are identical.

Evidence scores are relative measures. Confidence calibration belongs to the
complete geometry, scorer and target-selection procedure. Historical normalized
extras preserve their pre-exclusion same-V denominator and remain reproduction
diagnostics. Original density shares ordered transient reference edges within an
invocation under a 2 GiB estimated preparation allocation cap; oversized
requests fail explicitly and require fewer targets or queries.

Standalone reference resolution
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

GitHub latest/pinned releases and user-supplied tables, ZIPs and directories share
one resolver. Historical legacy references, richer primary bundles and AIRR
Rearrangement/Reactivity exports preserve independent observations and metadata.
Manifest roles, checksums, atomic publication and writer locks protect fetched inputs.
An explicit primary or AIRR selection fails when the release lacks that format.

Selected-receptor evidence
~~~~~~~~~~~~~~~~~~~~~~~~~~

Query identities, loci, V/J calls and pairing survive matching and join-back.
AIRR uses anchor-inclusive ``junction_aa``; ambiguous custom inputs require an
explicit convention. Supplied counts must be nonnegative integers.

CLI/API candidate reduction reports peptide–MHC alternatives, NED-v1 ranking,
reference/study/clonotype support and competing evidence. Optional fixed-ball
E/P calibration is distinct from posterior specificity confidence. Paired
reference evidence requires both chains in the same complex and reports detailed
chain identities. Finite paired controls have bounded rule-of-three corrections.

Compatibility and limits
~~~~~~~~~~~~~~~~~~~~~~~~

CLI output now includes hits, candidates, calls, descriptive summaries, ingestion
diagnostics and a run manifest. Calls preserve input rows; exact ranking ties
abstain. Default search threads are one. Samples run sequentially and native
search uses complete query batches per locus. VDJAM is the CLI/API default scoring matrix.

Requires ``seqtree>=1.1.1``, ``vdjtools>=5.0.1``, ``polars>=1.41.2,<2`` and
``scipy>=1.9`` for exact finite-control bounds and binomial tails.
HF benchmark snapshots are explicit, separate from GitHub release resolution.
Hard V/J calibration requires metadata-aware controls and fails explicitly.
Paired CLI V/J restrictions are currently unsupported and fail explicitly.
``first-hit`` exposes global adaptive first-hit enrichment through the CLI,
with fresh raw control indexing, original query rows and a provenance manifest.
``match --fresh-control`` and repeatable ``--control LOCUS=TABLE`` support fresh
raw-control manuscript runs. Single-chain ``--exclude-exact`` applies the same
puncture to target and control evidence. Paired exclusion removes only exact/exact
junction pairs and retains one-exact/other-neighbour evidence. Its all-count
finite-control method uses four marginal category Clopper–Pearson upper bounds,
fixed total failure budget ``1e-6``, and a binomial target tail plus that budget.
Empirical Cartesian counts, raw E and raw Poisson tails remain diagnostics.
The bound is explicitly conditional on IID category/target sampling and
independent background chains; deduplicated controls do not establish those
assumptions or unconditional biological calibration. Default paired Poisson
calibration remains unchanged.
Declared paired reference links survive string IDs, independent chain record IDs
and repeated normalization; conflicting links fail explicitly.
``search`` exposes fresh native batch matching, positional row identities,
counts-only output, same-key filtering and vectorized positional matrix scores.
Its manifest separates native build/search and positional rescoring times.
Repertoire-level statistical inference remains future work.

Graded neighbourhood annotation
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

``match --search-mode ball`` exposes fixed radii 1–5 without a global neighbour
cap. Unit-cost balls share one minimum-edit search; weighted balls use a complete
batch per radius. Fixed paired annotation retains its explicit joint control
calibration. Existing fixed-mode behaviour remains available.

The experimental fixed-K CLI/sample-runner mode and ``--top-k`` argument were
removed before publication. Historical ranked research APIs remain available for
reproducing earlier diagnostics. Their calibration and label ranks must not be
presented as the production neighbourhood scorer. Publishing seqtree 1.0.2
remains a dependency prerequisite for the pending release.

Repeated query junctions are searched once within each native batch, including
single-chain and paired marginal controls. Hits are expanded back to every query
row before evidence reduction, preserving distinct V/J calls, counts and pairing.
No computed search results are persisted between runs.

V-gene matching and germline model lookup preserve legitimate IMGT slash-containing
names (for example TRAV23/DV6 and TRBV24/OR9-2) while stripping allele suffixes.
These names must not be treated as decorations or collapsed to a different gene.
Historical benchmark exports that stripped slash suffixes retain their original
provenance and require explicit reconciliation before a fresh scientific comparison.

Legacy Java consumers
---------------------

The Python package follows the Java/Groovy implementation retained on the
`legacy-java branch <https://github.com/antigenomics/vdjmatch/tree/legacy-java>`_
and `Java 1.3.1 tag <https://github.com/antigenomics/vdjmatch/tree/1.3.1>`_.
Existing consumers use the pinned JitPack artifact
``com.github.antigenomics:vdjmatch:1.3.1``; Python releases do not replace it.

Installed-wheel verification
----------------------------

The release workflow installs the built wheel and its public dependencies in
a fresh virtual environment. From a source checkout, reproduce the smoke
check after building the wheel with ``python -m build --wheel``.

.. code-block:: bash

   python -m venv /tmp/vdjmatch-wheel-smoke
   /tmp/vdjmatch-wheel-smoke/bin/python -m pip install dist/vdjmatch-*.whl
   /tmp/vdjmatch-wheel-smoke/bin/python -I tests/wheel_smoke.py
   /tmp/vdjmatch-wheel-smoke/bin/python -I tests/wheel_pgen_smoke.py

The smoke script runs the installed CLI from a temporary directory. It uses
the synthetic reference and AIRR examples from :doc:`tutorial`, plus a small
mouse paired reference and a one-clonotype repertoire. Add ``--fetch-latest``
to exercise normal public VDJdb acquisition in an empty cache and record the
release tag and checksum. The public download requires network access.

To check the published wheel, use the same commands in a new environment
after installing it with ``pip install --only-binary=:all: vdjmatch``.

The composed Pgen check passes VDJtools-generated TSV and Parquet inputs
through both installed CLIs. It compares probabilities across worker counts
and verifies the errors for missing explicit V/J columns.

Check releases in seqtree, ARDA, VDJtools, VDJmatch order. Verify any
unchanged dependency against the new upstream wheel, and advance a minimum
version only after a compatible wheel is available on PyPI.

For full acceptance benchmarks, record the source commit, wheel hash,
resolved dependency versions, reference release and checksum, query and null
input checksums, and scorer and benchmark-mask options alongside the results.
The synthetic calibration and mock outputs verify the CLI and file contracts.
