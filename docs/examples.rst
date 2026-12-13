Examples
========

For published data, start with :doc:`human TRB gene usage <notebooks/gene_usage>`
or :doc:`paired mouse receptors <notebooks/paired_neighbors>`. To find the
nearest receptors in your own table and count their abundance by sample,
follow :doc:`distances`.

Run three small offline workflows from raw inputs to CLI tables. For longer
lessons with rendered code, figures and results, continue to :doc:`notebooks`.

Setup
-----

Install vdjmatch in an isolated environment and obtain the complete
`examples directory <https://github.com/antigenomics/vdjmatch/tree/master/examples>`_,
keeping ``inputs`` beside the scripts. Activate the environment so
``vdjmatch`` is on ``PATH``. The scripts use four native threads and a supplied
offline reference.

The inputs are synthetic software fixtures. ``DEMO_A`` and ``DEMO_B`` are
demonstration labels, rather than experimental binding labels.

Annotate a cohort
-----------------

From the repository root, choose a new output directory:

.. code-block:: sh

   sh examples/annotate.sh annotation-demo

To use an existing VDJdb build, provide its primary table as the second argument:

.. code-block:: sh

   sh examples/annotate.sh build-demo /path/to/build/tables/vdjdb.parquet

A legacy table is also accepted. AIRR bundles need receptor species metadata
for species-filtered annotation; VDJdb AIRR exports without that field should
use the primary or legacy reference instead. This only annotates
the supplied synthetic queries; it does not rebuild the database or measure
biological accuracy. The manifest records the chosen reference identity.

The cohort contains four single-chain rows across two samples and two paired
receptors, including an incomplete pair. In ``cohort.queries.tsv``, find
the ``UNKNOWN`` V call for ``q2`` in sample B. Inspect ``resolved_v_b``,
``v_fallback_b`` and ``v_proposals_b`` together. A proposal based on the
junction is an inference. With the bundled templates the example reports
``TRBV19*01``, a true fallback flag and three proposals. Keep the submitted
call in the source record.

.. list-table:: Annotation outputs
   :header-rows: 1

   * - File
     - What it shows
   * - ``*.queries.tsv``
     - Source identities and ingestion dispositions
   * - ``*.selection.tsv``
     - Selected evidence, ambiguity and unsupported queries
   * - ``*.manifest.json``
     - Reference identity, scoring options and resources

* :doc:`Read the rendered notebook <notebooks/annotation>`
* :download:`Notebook source <../examples/annotation.ipynb>` · :download:`Shell script <../examples/annotate.sh>`
* :download:`Offline reference <../examples/inputs/reference.tsv>` · :download:`Sample metadata <../examples/inputs/samples.tsv>`
* :download:`First AIRR sample <../examples/inputs/cohort/sample_a.tsv>` · :download:`Second AIRR sample <../examples/inputs/cohort/sample_b.tsv>`
* :download:`Paired sample <../examples/inputs/paired.tsv>`

Compare exact-hit policies
---------------------------

.. code-block:: sh

   sh examples/compare.sh comparison-demo

This runs the same VDJmatch scorer with ordinary exact-hit retention and with
``--exclude-exact``. It writes ``exact-retained.selection.tsv`` and
``exact-excluded.selection.tsv``. The reference stays fixed. The notebook
compares the selected targets and scores on the same synthetic queries.

* :doc:`Read the rendered notebook <notebooks/comparison>`
* :download:`Notebook source <../examples/comparison.ipynb>` · :download:`Shell script <../examples/compare.sh>`

Check database presence
-----------------------

.. code-block:: sh

   sh examples/database.sh database-demo

The supplied three-query table and one synthetic raw control produce these
columns in ``database-demo/presence.database.tsv``:

.. list-table:: Exact CLI output for the synthetic diagnostic
   :header-rows: 1

   * - Query
     - Exact junction
     - Nearest edits
     - Both-direction P
     - Status
   * - ``exact``
     - true
     - 0
     - 1.0
     - matched
   * - ``near``
     - false
     - 1
     - 1.0
     - matched
   * - ``unsupported``
     - false
     - unavailable
     - 1.0
     - no_hit

Pgen is recalculated from the bundled model. This deliberately small control
places its rare query strata near the synthetic reference; exact and near
matches are therefore common under its null, and both directional tails are
one. The unsupported query has both tails one and a zero estimated null match
rate. The example demonstrates source ingestion, stratification, retained exact
overlaps and the distinction between presence, a score-tail P-value and an
any-match rate. The fixture does not validate a biological null.

* :download:`Shell script <../examples/database.sh>`
* :download:`Queries <../examples/inputs/database_queries.tsv>` · :download:`Single synthetic control <../examples/inputs/database_control.tsv>`
* :doc:`Interpret the two directions <control-calibration>`

Continue with biological data
-----------------------------

Compare three retained scores from the terminal:

.. code-block:: sh

   python examples/accuracy.py --benchmark /path/to/airr_benchmark \
     --reference reference.zip --germline-background raw-prior.airr.tsv \
     --sorted-input original-sorted.tsv --threads 4 --output accuracy-run

The raw prior supplies junction/V/J observations for original density scoring.
The optional original sorted table supplies LLW and LLL population labels in
``source_epitope``, ``epitope`` or ``antigen.epitope`` and its original gene calls.
Omitting it uses the mirror's sorted observations and labels that contrast
explicitly. The complete mirror panels remain separate positive/control tasks.

``accuracy.tsv`` gives counts, ROC-AUC and average precision for original,
gap-block and stem4 evidence. ``observations.tsv`` retains all three scores;
``rank-cases.tsv`` identifies individual ranking errors, and
``operating-counts.tsv`` gives TP/FP/FN/TN at observed score thresholds.
When a method supplies no finite scores for a task, ``accuracy.tsv`` marks
it ``no_finite_scores`` with blank ROC-AUC and average precision. The
case rows are retained with blank ranking scores and rank losses.
Each case's rank loss is the fraction of opposite-class rows that rank in the
wrong order, counting a tie as one half. Its task mean equals 1 minus ROC-AUC;
larger values identify worse rankings. Source labels stay unchanged.
``resources.tsv`` records each complete CLI stage's runtime, sampled process-tree
RAM, occupied cores and live threads. SVG/PDF/PNG figures are exported alongside
the tables. Every invocation rebuilds from raw inputs in a new output directory.
These comparisons rank declared assay targets; they do not calibrate a call.

Score all locally available vaccination repertoires with their metadata:

.. code-block:: sh

   python examples/vaccination.py --dataset /path/to/airr_yfv19 \
     --reference reference.zip --threads 4 --memory-gb 24 --output vaccination-run

This retains every eligible TRB junction/V/J clonotype and technical replicate,
using the author-declared A*02 restriction. For each replicate, ``coverage.tsv``
reports raw TRB reads, eligible TRB reads, and exclusion counts. Eligible
records have a junction of valid amino acids and a supplied V call. The
runner retains and flags valid junctions with noncanonical anchor residues.
``observations.tsv`` joins fresh CLI scores back to each replicate.
``support.tsv`` counts radius and exact-junction evidence among eligible
clonotypes. ``evidence-coverage.tsv`` ranks those clonotypes by LLW evidence,
with each set of score ties entering together. The cumulative read fraction
divides the reads in the included clonotypes by all eligible TRB reads
from that replicate. Fractions are blank for replicates with zero eligible
reads. Raw identities and detailed outputs stay private.

The :doc:`notebooks` gallery covers receptor annotation, exact-hit eligibility,
clustering and repertoire reporting. See :doc:`performance` for measured
workload sizes, runtime and memory.

Execution notes
---------------

Every run rebuilds CLI tables in a fresh directory. The scripts reject an
existing output directory and propagate CLI failures. Notebooks invoke the
CLI with their kernel's interpreter and a bounded timeout; documentation
builds render saved outputs without executing them.

Use :doc:`how-to` for your own formats, :doc:`explanation` to interpret evidence,
and :doc:`cli`/:doc:`api` for command and library details.


From examples to manuscript interpretation
-------------------------------------------

The offline annotation/comparison notebooks teach file and score semantics.
The vaccination notebook reports annotation neighbourhood evidence, not the
mock-reference enrichment test. Read :doc:`repertoire-method` for the tested
bulk and paired operating points, V/J restrictions and aggregation choices,
and :doc:`how-to` for an explicit paired chain-test command.

Repertoire enrichment with complete mock evidence
-------------------------------------------------

Use ``repertoire-exact --abundance-metrics`` to retain abundance-aware matched
richness and the matched-subset Hill comparisons. For a completed calculation,
``repertoire-report`` shows the observed endpoint against all 200 mock panels,
with primary empirical P values, secondary BH q values and real/mock ratios.
The worked shell example is ``examples/repertoire_report.sh``. It consumes final
CLI tables; it performs no new sampling or inference.

Lead interpretation with detectable enrichment after challenge and the recorded
prechallenge result. Preserve donor replicas, report the best observed
postchallenge timepoint explicitly, and retain all timepoints in the evidence
record. Compare raw-count and finite-effort richness effects for recovered
libraries. Paired receptor support additionally requires the declared chain,
pMHC and HLA predicates and remains distinct from chain-level significance.
