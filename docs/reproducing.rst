Reproducing the paper
=====================

The manuscript builds figures and typesets recorded tables. The analysis
project prepares assay inputs, runs the installed CLI and reduces its outputs.
Rebuilding the document checks the deposits. Recomputing a measurement also
requires the matching software, reference, model parameters and raw inputs.

Recorded results and new runs
-----------------------------

The six functional views and the calibration replay use the pair-relative
VDJAM rule from VDJmatch ``afae56e2694011de4db51044f341731a6d11faa9`` with
seqtree 1.5.2. Use analysis revision ``5aaba94171f49fa0859cfddc261e5b392ce4520b``
for the replay commands. The deposited assay README gives the commands and
identifies the raw query banks and junction prior. The separate
``paper_ka`` stage verifies the twelve 20,000-query banks used for the tail
fits. Keep them separate from the 1,000-query final-call banks. The
manuscript's ``ANALYSIS_SCRIPTS.md`` identifies the separate versions used for
clustering, repertoire studies and historical comparisons.

Use the current scorer for new runs. Its aligned BLOSUM62 V-region penalties,
retention weights and allele handling can change rankings. Rebuild matched
null distributions before applying thresholds. Preserve the reference model
when excluding exact hits from the hit list.

Main figures
------------

.. list-table::
   :header-rows: 1
   :widths: 15 35 50

   * - Figure
     - Source
     - What to check
   * - 1
     - Workflow diagram
     - The illustrated scores explain the calculation.
   * - 2
     - Junction-prior count tables and ``export_junction_costs.py``
     - Preserve the pair-relative projection and source table precision.
   * - 3
     - Neighbourhood example and structural atlas
     - The contact maps are fixed inputs. Structural processing is separate
       from sequence matching.
   * - 4
     - ``vdjmatch score`` and the functional assay reductions
     - TCRvdb retains exact hits. Measured NLV excludes only source-exclusive
       hits from issue 252. The three-target panel uses its own mini-database
       with exact hits masked. Compare within each receptor view.
   * - 5
     - Distance graphs, clustering and retained-label summaries
     - The single-chain and paired partitions and the paired retention
       frontier have distinct rosters. Use the script roster for each panel.
   * - 6
     - ``vdjmatch repertoire-exact`` and cohort summaries
     - Use the recorded vaccination and challenge inputs, sampling units,
       Pgen settings and matching rule for each cohort.

For an independent check, run ``make`` in a clean manuscript checkout.
The analysis script ``check_paper_deposits.py`` compares the submission
archive with the original functional and calibration outputs. Its
``--primary-only --include-pgen`` mode checks the primary series without
requiring private comparator predictions.

Public reference helpers
------------------------

Use these public names for analysis scripts.

.. list-table::
   :header-rows: 1
   :widths: 46 54

   * - Was
     - Is
   * - ``cli.score._all_valid``
     - :func:`vdjmatch.reference.mark_valid_junctions`
   * - ``cli.repertoire_exact._functional_genes``
     - :func:`vdjmatch.reference.functional_genes`
   * - ``cli.repertoire_exact._source``
     - :func:`vdjmatch.reference.read_repertoire_source`
   * - ``evalue.mock_reference._pgen_model_identity``
     - :func:`vdjmatch.reference.pgen_model_identity`

Pinning a run of your own
-------------------------

.. code-block:: bash

   mkdir -p run
   vdjmatch --version > run/stack.txt
   vdjmatch annotate queries.tsv \
     --vdjdb "$VDJDB_ZIP" \
     --output-prefix run/annotation

Set ``VDJDB_ZIP`` to the verified local release archive. The paper used the
legacy bundle from 2026-11-06 with SHA-256
``abf2797546753ed8a8c02c05d849a46514d903798d27ddd1ec3d38746471b82f``.
Omitting ``--vdjdb`` selects :func:`~vdjmatch.db.vdjdb.reference_tag`.
For this command, keep ``run/annotation.manifest.json`` alongside the output
tables. The edit-search command ``vdjmatch match`` also writes ``*.params.json``.
