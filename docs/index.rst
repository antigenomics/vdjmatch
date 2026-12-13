vdjmatch
========

.. raw:: html

   <div class="proj-intro">
     <p class="proj-intro__eyebrow">TCR specificity and repertoire annotation</p>
     <p class="proj-intro__lead">From receptor sequences to peptide–MHC evidence.
     Annotate TRA/TRB receptors, paired-chain receptors or whole repertoires while keeping
     source identities, competing labels and unsupported queries visible.</p>
     <p class="proj-intro__links">
       <a href="tutorial.html">Get started</a><span>·</span>
       <a href="cli.html">Command line</a><span>·</span>
       <a href="examples.html">Examples</a><span>·</span>
       <a href="notebooks.html">Notebooks</a>
     </p>
   </div>

Version |release|. Install the published package and annotate your AIRR table:

.. code-block:: sh

   python -m pip install vdjmatch
   vdjmatch annotate sample.tsv --threads 4 -o annotation

For unreleased changes, install the checkout with ``python -m pip install .``.
The command fetches the pinned VDJdb release on first use. Open
``annotation.selection.tsv`` for ranked peptide–MHC evidence and
``annotation.queries.tsv`` for input dispositions. The separate ``match``
command searches within an edit budget.
Use ``--vdjdb reference.zip`` to pin a release or
``--vdjdb reference.tsv`` for a compatible local table. Start with the
synthetic inputs in :doc:`examples` or explore :doc:`published receptor data <notebooks>`.

.. raw:: html

   <div class="proj-card-grid">
     <a class="proj-card" href="tutorial.html">
       <span class="proj-card__type">Tutorials</span>
       <h3>Annotate your first receptors</h3>
       <p>Install, run a small offline cohort and paired sample, then read the output tables.</p>
     </a>
     <a class="proj-card" href="how-to.html">
       <span class="proj-card__type">How-to guides</span>
       <h3>Run your own cohort</h3>
       <p>Choose a reference, prepare AIRR inputs, preserve pairing and set a resource budget.</p>
     </a>
     <a class="proj-card" href="cli.html">
       <span class="proj-card__type">Reference</span>
       <h3>Look up a command</h3>
       <p>Find flags, input contracts and output fields for annotation and calibration.</p>
     </a>
     <a class="proj-card" href="explanation.html">
       <span class="proj-card__type">Explanation</span>
       <h3>Understand the scores</h3>
       <p>Interpret reference support, competing labels, paired evidence and false-call calibration.</p>
     </a>
   </div>

Explore a worked example
------------------------

.. raw:: html

   <div class="proj-card-grid">
     <a class="proj-card proj-card--wide" href="distances.html">
       <h3>Find nearby receptors and measure sample coverage</h3>
       <p>Keep tied neighbors, count each matched row once and retain samples with no hits in Python or the CLI.</p>
     </a>
     <a class="proj-card" href="examples.html">
       <h3>Examples gallery</h3>
       <p>Run cohort annotation, compare exact-hit policies and check database presence.</p>
     </a>
     <a class="proj-card" href="notebooks.html">
       <h3>Notebooks gallery</h3>
       <p>Explore human gene usage and paired mouse receptors in published data.</p>
     </a>
   </div>

Use the :doc:`api` to integrate annotation into Python, consult :doc:`releases`
for release changes, and read :doc:`scoring` for the detailed score derivation.
Native search uses `seqtree <https://github.com/antigenomics/seqtree>`_;
ingestion uses `vdjtools <https://github.com/antigenomics/vdjtools>`_.

Algorithm overview
------------------

.. image:: ../assets/algorithm-overview.svg
   :alt: VDJmatch workflow and scoring for receptor annotation and repertoire enrichment.
   :width: 100%
   :class: only-light

.. image:: ../assets/algorithm-overview-dark.svg
   :alt: VDJmatch workflow and scoring for receptor annotation and repertoire enrichment.
   :width: 100%
   :class: only-dark

.. toctree::
   :hidden:
   :maxdepth: 2
   :caption: Tutorials

   Getting started <tutorial>
   Worked notebooks <notebooks>

.. toctree::
   :hidden:
   :maxdepth: 2
   :caption: How-to guides

   Workflows <how-to>
   Find nearby receptors <distances>
   Examples <examples>
   Laptop resources <performance>

.. toctree::
   :hidden:
   :maxdepth: 2
   :caption: Reference

   Command line <cli>
   Python API <api>
   Reproducing the paper <reproducing>
   releases

.. toctree::
   :hidden:
   :maxdepth: 2
   :caption: Explanation

   Evidence and calibration <explanation>
   Repertoire method and parameters <repertoire-method>
   Two control directions <control-calibration>
   Algorithm diagrams <algorithms>
   Score derivation <scoring>
   Frozen VDJmatch formalism <score-formalism>
   Junction matching and repertoire structure <score-structure>
   Rearrangement-origin models <rearrangement-origin>
   Selection and information <selection-information>
   pgen
   compendium
