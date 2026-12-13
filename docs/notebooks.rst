Worked notebooks
================

Explore two published receptor panels, then use small synthetic examples
to learn annotation, clustering and repertoire reporting. Each of the seven
Jupyter notebooks includes its results and a source download.

Published receptor panels
-------------------------

.. raw:: html

   <div class="proj-card-grid">
     <a class="proj-card" href="notebooks/gene_usage.html">
       <span class="proj-card__type">Human TRB · VDJdb</span>
       <h3>Which V genes and junction lengths are common?</h3>
       <p>Count all 16,424 GILGFVFTL records for HLA-A*02:01. Distinguish repeated records from distinct junctions.</p>
     </a>
     <a class="proj-card" href="notebooks/paired_neighbors.html">
       <span class="proj-card__type">Mouse TRA + TRB · VDJdb</span>
       <h3>Which paired receptors are nearest to others?</h3>
       <p>Link 178 chains into 89 pairs from the TVYGFCLL panel. Keep ties and count each selected pair once.</p>
     </a>
   </div>

Receptor annotation
-------------------

.. raw:: html

   <div class="proj-card-grid">
     <a class="proj-card proj-card--wide" href="notebooks/vdjdb_annotation.html">
       <span class="proj-card__type">01 · VDJdb release</span>
       <h3>Why can one query return several candidates?</h3>
       <p>Two synthetic β chains each match two peptide–MHC candidates in the
       official release. Trace four ambiguous rows back to two queries.</p>
     </a>
     <a class="proj-card" href="notebooks/annotation.html">
       <span class="proj-card__type">02 · Offline</span>
       <h3>How do I keep paired and single-chain results separate?</h3>
       <p>Supply a custom reference. Trace repeated source IDs, an inferred V gene
       and a pair with a missing β chain.</p>
     </a>
     <a class="proj-card" href="notebooks/comparison.html">
       <span class="proj-card__type">03 · Offline</span>
       <h3>Which neighbours support the annotation?</h3>
       <p>Exclude exact junctions from the hit list and check the remaining
       evidence for each query against the same reference.</p>
     </a>
   </div>

Clustering and repertoire enrichment
-------------------------------------

.. raw:: html

   <div class="proj-card-grid">
     <a class="proj-card" href="notebooks/clustering.html">
       <span class="proj-card__type">04 · Offline</span>
       <h3>Which receptors form neighbourhoods?</h3>
       <p>Plot all pairwise distances for nine β chains. Find dense groups
       and keep unassigned receptors in the population.</p>
     </a>
     <a class="proj-card" href="notebooks/repertoire_evidence.html">
       <span class="proj-card__type">05 · Offline</span>
       <h3>How large is the repertoire effect?</h3>
       <p>Read the observed endpoint alongside all 200 mock panels.
       Verify that the report preserves the supplied P and q values.</p>
     </a>
   </div>

The annotation lessons follow the manuscript’s receptor search. A selected
target is a candidate for investigation. The examples have no matched
calibration bank and give no empirical false-call rate. Clustering uses
sequence distances alone. The repertoire lesson starts from synthetic
final tables and illustrates reporting. See :doc:`repertoire-method` for
the generation and matching of mock panels.

These questions recur in studies of
`curated receptor annotations <https://pubmed.ncbi.nlm.nih.gov/28977646/>`_
(doi:10.1093/nar/gkx760),
`specificity groups <https://pubmed.ncbi.nlm.nih.gov/28636589/>`_
(doi:10.1038/nature22976) and
`clonal responses after vaccination <https://pubmed.ncbi.nlm.nih.gov/32081129/>`_
(doi:10.7554/eLife.53704). Each public-data lesson identifies its source and counting unit.

Run the lessons
---------------

Keep the complete `examples directory <https://github.com/antigenomics/vdjmatch/tree/master/examples>`_
together. From the checkout root, install the matching package in an
isolated environment and select that interpreter in Jupyter. Open a notebook
from the repository root or the examples directory.

.. code-block:: sh

   uv venv .venv-gallery
   uv pip install --python .venv-gallery/bin/python \
     -r examples/requirements-notebooks.txt
   .venv-gallery/bin/python examples/check_gallery.py NEW_OUTPUT_DIRECTORY

The :download:`checker <../examples/check_gallery.py>` runs four offline
notebooks and three shell workflows. It saves fresh outputs and per-cell
timings. Add ``--vdjdb-reference /path/to/release.zip`` to run all three VDJdb
lessons with the `6 November 2026 archive <https://github.com/antigenomics/vdjdb-db/releases/download/2026-11-06/vdjdb-legacy-2026-11-06.zip>`_
used for the saved output. In Jupyter set ``VDJMATCH_EXAMPLE_VDJDB`` to
the ZIP path or let VDJmatch fetch its default release. The other lessons
need no downloads after installation. Sphinx renders saved outputs and
never executes cells. See :doc:`examples` for shell commands and inputs.

Additional research material
----------------------------

The :doc:`precursor method <notebooks/precursor>`,
:doc:`model estimates <notebooks/precursor_estimates>` and
:doc:`interactive compendium <compendium>` cover precursor frequency.
The :doc:`full vaccination workflow <notebooks/vaccination>` is an
unexecuted cohort draft. These larger workflows are separate from the
seven lessons. Only use ``--scientific`` with the required data mirrors
(``AIRR_BENCHMARK`` and ``AIRR_YFV19``) and network access.
See :doc:`performance` for measured resource requirements.

.. toctree::
   :hidden:

   Human TRB gene usage <notebooks/gene_usage>
   Paired receptor neighbors <notebooks/paired_neighbors>
   VDJdb annotation <notebooks/vdjdb_annotation>
   Custom reference annotation <notebooks/annotation>
   Exact-hit policy <notebooks/comparison>
   Receptor clustering <notebooks/clustering>
   Repertoire evidence report <notebooks/repertoire_evidence>
   Vaccination repertoire <notebooks/vaccination>
   Precursor estimates <notebooks/precursor_estimates>
   Precursor method <notebooks/precursor>
