Reproducing the paper
=====================

Every figure and table in the paper is drawn from a recorded table, and every recorded
table is the output of one of the commands below. This page is the map.

The command line designs and scores; the statistics and the plots live in the analysis
repository. That split is deliberate, but it is only honest if the core calculation is
reachable from the installed package. Where one is not yet exposed, the row says so.

Before anything else
--------------------

Record the stack and pin the catalogue. Every recipe below starts here:

.. code-block:: bash

   vdjmatch --version
   vdjmatch update --pin 2026-11-06 --asset legacy --cache ./reference-inputs

The fetch verifies the asset against the release's ``manifest.json`` and ``SHA256SUMS``
and refuses it if they disagree. The legacy bundle of ``2026-11-06`` is
``vdjdb-legacy-2026-11-06.zip``, SHA-256 ``abf27975…`` -- the catalogue the paper reports.
See :ref:`cli-provenance`.

The map
-------

.. list-table::
   :header-rows: 1
   :widths: 20 34 46

   * - Float
     - Command that produced its input
     - Notes
   * - Figure 1
     - none
     - A drawn schematic. It carries no data and states the score of equation (1).
   * - Figure 2, Supplementary Figures S2–S7
     - ``vdjmatch vx-fixed-target``
     - Scores a comparator's own declared target rectangle, with ``--exclude-exact`` for
       the benchmark hit-list mask. This is the matched-rectangle replay, a different
       task from the catalogue search, and the two sets of values are not interchangeable.
   * - Figure 3
     - ``vdjmatch vx-base``
     - The frozen receptor score over the internally sorted NLV cohort. The precision
       --recall reduction that the panel plots is an analysis script.
   * - Figure 4
     - ``vdjmatch vx-base``, then the clustering reduction
     - Graph construction, partitioning and the cluster metrics are **not** subcommands
       today; they are driven by ``cluster_by_class.py`` and ``cluster_radius_replay.py``
       in the analysis repository against the installed package.
   * - Figure 5, Supplementary Figure S9
     - ``vdjmatch vx-base`` then ``vdjmatch vx-evalue``
     - The score and margin surfaces over each generated null bank, and the calibrated
       call decision on top of them. ``paired-vx-base`` and ``paired-vx-evalue`` are the
       genuinely paired counterparts.
   * - Figure 6, Supplementary Figure S10
     - ``vdjmatch repertoire-exact``
     - One batched search per population, at the radius the row names.
   * - Figure 7
     - none
     - Retrieval under an alternative substitution matrix is an analysis script,
       ``matrix_retrieval.py``, against the installed package; ``vx-base`` has no option
       that selects the matrix. The structural contact counts are a separate tabulation.
   * - Supplementary Table S1 (eligibility)
     - none
     - Generated from the recorded eligibility ledger; every cell is a count of recorded
       rows, so regenerating it is the contract that keeps it true.

What is not here yet
--------------------

The PR and ROC reductions, the clustering metrics and the figure scripts are analysis
code, and the resource contract allows that for post-analysis. What it does not allow is
a *core* calculation reachable only through a private import, because a leading
underscore is not a contract.

Four such imports existed; they are now public and tested, in :mod:`vdjmatch.reference`:

.. list-table::
   :header-rows: 1
   :widths: 46 54

   * - Was
     - Is
   * - ``cli.paired_vx_base._all_valid``
     - :func:`vdjmatch.reference.mark_valid_junctions`
   * - ``cli.repertoire_exact._functional_genes``
     - :func:`vdjmatch.reference.functional_genes`
   * - ``cli.repertoire_exact._source``
     - :func:`vdjmatch.reference.read_repertoire_source`
   * - ``evalue.mock_reference._pgen_model_identity``
     - :func:`vdjmatch.reference.pgen_model_identity`

The private names still work. What remains is the reductions themselves: until they are
exposed, a row naming an analysis script is reproducible through the package plus that
repository, not the package alone.

Pinning a run of your own
-------------------------

.. code-block:: bash

   vdjmatch --version > run/stack.txt
   vdjmatch annotate queries.tsv \
     --vdjdb reference-inputs/.../vdjdb-legacy-2026-11-06.zip \
     --output-prefix run/annotation

``--vdjdb`` on an explicit archive is the strongest form: it names the bytes rather than
a tag. Without it the run resolves :func:`~vdjmatch.db.vdjdb.reference_tag`, which is a
fixed release and not the newest one, and records what it used in the run's
``*.params.json``.
