Annotate single and paired receptors
====================================

Run one command and read the VDJmatch ``score``. Larger values indicate stronger
reference evidence. Use the matching calibration described in
:doc:`explanation` to decide whether to call a match.

The annotation workflow uses the curated manuscript reference population by default.
Pass ``--reference-population all-valid`` for the preserved all-valid baseline.
Exact evidence remains included in ordinary annotation.

Single-chain input
------------------

A tab-separated file contains one receptor per row. ``junction_aa`` includes
the conserved terminal residues; ``v_call`` and ``locus`` identify its V gene
and chain. These are the supplied synthetic example rows:

.. literalinclude:: ../examples/inputs/cohort/sample_a.tsv
   :language: text

Run
~~~

.. code-block:: sh

   vdjmatch annotate examples/inputs/cohort/sample_a.tsv \
     --vdjdb examples/inputs/reference.tsv --locus TRB \
     --threads 4 -o single

Read the output
~~~~~~~~~~~~~~~

``single.selection.tsv`` reports one row per winning peptide–MHC. A unique winner
has ``ranked_evidence``. Ties produce one ``ambiguous`` row per tied target.
Higher scores indicate stronger evidence. Read ``selected_mhc_a``,
``selected_mhc_b`` and ``selected_mhc_class`` together with the peptide. Selected columns
from the verified example are shown below; the full table preserves input IDs.

.. list-table:: Single-chain result
   :header-rows: 1

   * - sequence_id
     - selected_epitope
     - score
     - selection_status
   * - q1
     - DEMO_A
     - 1.585
     - ranked_evidence
   * - q2
     - DEMO_A
     - 1.585
     - ranked_evidence

Both receptors rank the synthetic label DEMO_A first. These scores rank
reference evidence. Add a matched null bank to apply a call threshold.

Paired input
------------

Put observed alpha and beta chains on the same row, with a stable ``clone_id``.
Do not manufacture pairs from independent single-chain receptors.

.. literalinclude:: ../examples/inputs/paired.tsv
   :language: text

Run
~~~

.. code-block:: sh

   vdjmatch annotate examples/inputs/paired.tsv \
     --vdjdb examples/inputs/reference.tsv --locus paired \
     --threads 4 -o paired

Read the output
~~~~~~~~~~~~~~~

``paired.selection.tsv`` reports evidence against genuine paired reference keys.

.. list-table:: Paired result
   :header-rows: 1

   * - clone_id
     - selected_epitope
     - score
     - selection_status
   * - pair1
     - DEMO_A
     - 1.585
     - ranked_evidence
   * - pair2
     - unavailable
     - unavailable
     - no_support

The complete pair ranks DEMO_A first. The second row lacks a beta chain and
keeps its identity and missing-chain disposition. Its alpha evidence is in
``paired.TRA.selection.tsv``. The marginal tables include unlinked reference
chains and report ranked evidence independently of paired calls.

Parameters that change the question
-----------------------------------

.. list-table:: Main options
   :header-rows: 1

   * - Parameter
     - Meaning
   * - ``--vdjdb reference.tsv``
     - Fix the reference used for all comparisons. Omit to use the release pinned by the installed version.
   * - ``--locus TRA|TRB|paired``
     - Choose the receptor population; automatic routing is the default.
   * - ``--exclude-exact``
     - Remove exact query evidence for a benchmark. Ordinary annotation keeps it.
   * - ``--epitope DEMO_A``
     - Restrict candidates and competing references. With one peptide there is no other-peptide background.
   * - ``--mhc-a 'HLA-A*02' --mhc-match compatible``
     - Include compatible class I heavy chains. HLA-B and HLA-C also belong in ``--mhc-a``. The default compares exact MHC fields.
   * - ``--mhc-b 'HLA-DRB1*04' --mhc-match compatible``
     - Select a class II beta chain. Supply both ``--mhc-a`` and ``--mhc-b`` for DQ or DP.
   * - ``--antigen-species HomoSapiens``
     - Select self-derived peptides for a human receptor reference labelled with that antigen species.
   * - ``--threads 4``
     - Use a budget of four CPU workers for the same score calculation.

Install and reproduce everything above
--------------------------------------

.. code-block:: sh

   python -m venv .venv
   . .venv/bin/activate
   git clone --depth 1 https://github.com/antigenomics/vdjmatch.git
   cd vdjmatch
   python -m pip install .
   sh examples/annotate.sh annotation-demo

The script runs the supplied single-chain cohort and paired inputs from scratch.
The second cohort file contains an unknown V call. ARDA proposes three
modelled candidates for that junction. Inspect ``resolved_v_b`` and
``v_proposals_b`` in the query table before interpreting the result.
For real data, replace the
input and reference paths. See :doc:`explanation` for significance and
:doc:`algorithms` for the scoring steps.

.. _assay-score-workflow:

From receptor geometry to assay evidence
----------------------------------------

For each query, VDJmatch aligns the trimmed core of its full junction and adds
the distance between its V-region contact residues. In a linked receptor,
both chains are compared with the same reference pair. At successive target
neighbours, the inverse-rank score compares the enclosed fractions of target
and other-peptide keys, incorporates target proximity and averages over
neighbourhood sizes. :doc:`score-formalism` defines the terms. The empirical
E-value needs a matched null distribution of the winning score
(:ref:`cli-annotate`).

To inspect every target score, run this example on the supplied synthetic
queries and two-target reference. Use a fresh output directory.

.. code-block:: sh

   vdjmatch score examples/inputs/database_queries.tsv \
     --reference examples/inputs/reference.tsv --reference-format labels \
     --species human --locus TRB --neighborhood inverse-rank \
     --score-matrix vdjam --score-regions cdr12-fmu --score-position-weighting auto \
     --threads 2 --output-dir example-scores

In ``example-scores/base.npz``, the array ``base`` holds one row per query
in ``queries.tsv`` and one column per pMHC in ``targets.tsv``.
``maxima.tsv`` records the maximum and tied winners.
``manifest.json`` identifies the inputs and resolved scoring rule.

**Junction context.** The example uses the same pair-relative VDJAM
geometry as the functional assays. The package includes ``transitions.tsv``,
``codon-origin-counts.tsv`` and ``position-origin-context.tsv``. The scorer
uses these counts to adjust a substitution for junction length, position
and preceding residue. ``--score-position-weighting auto`` sets the separate
positional weighting. The manifest records the three count-file digests.

.. list-table:: Matching the output to the experimental question
   :header-rows: 1
   :widths: 18 42 40

   * - Assay
     - Reference and exact-hit policy
     - Quantity to read
   * - TCRvdb CD69
     - Use the release ZIP with ``--vdjdb`` and the eight full pMHCs with
       ``--search-targets targets.tsv``. Keep exact hits in TRA, TRB and paired views.
     - For each construct, read the matrix column of its assayed pMHC. This
       measures evidence for the declared annotation.
   * - NLV binding
     - Score TRA and TRB separately against the release. Supply
       ``--exclude-source-exact https://github.com/antigenomics/vdjdb-db/issues/252``.
       Exact hits supported by another source remain eligible.
     - Read the NLV target score for each receptor to rank binders and
       nonbinders. Other target columns can win the open-set search.
   * - ELA/LLL/LLW co-staining
     - Supply the declared three-target reference with ``--reference-format labels``,
       ``--locus TRB`` and ``--exclude-exact``. The hit mask preserves the fixed reference.
     - Read the top target and tie status for each construct. Compute recall
       within each measured class and macro recall across the three classes.

With the prepared assay tables in ``queries/`` and a pinned ``reference.zip``,
run the following commands in a fresh directory. These inputs are separate
from the synthetic example. Keep the entire score matrix for each assay.

.. code-block:: sh

   for view in TRA TRB paired; do
     vdjmatch score "queries/tcrvdb-$view.tsv" --species human --locus "$view" \
       --vdjdb reference.zip --search-targets queries/tcrvdb-targets.tsv \
       --output-dir "tcrvdb-$view"
   done
   for locus in TRA TRB; do
     vdjmatch score "queries/nlv-$locus.tsv" --species human --locus "$locus" \
       --vdjdb reference.zip \
       --exclude-source-exact https://github.com/antigenomics/vdjdb-db/issues/252 \
       --output-dir "nlv-$locus"
   done
   vdjmatch score queries/three-label-queries.tsv --species human --locus TRB \
     --reference queries/three-label-reference.tsv --reference-format labels \
     --exclude-exact --output-dir three-label

Testing a repertoire for enrichment
-----------------------------------

For the compiled bulk reference-panel calculation use ``repertoire-exact``.
Supply a sample manifest, VDJdb reference, distinct junction/V/J probes and
model-generated V/J counts. Optional ``joint_pgen`` probe values preserve a
specific probability model asset. Choose ``--sampler r --pool-mhc`` only when
reproducing the original single-epitope union; ordinary target labels retain
full pMHC. Declare correction groups with ``--fdr-group`` and inspect both
source-row and read-abundance endpoints. The complete command is in :doc:`cli`.

The flexible mode below uses marginal Pgen and distinct-receptor counting,
so it is a separate comparison rather than the same calculation.


Use ``vdjmatch bet samples.tsv --null reference`` for a fixed
observed repertoire tested against Pgen-matched mock epitope corpora. The sample
manifest contains ``sample_id`` and ``path``; pass the VDJdb reference and raw
control population explicitly. ``--mock-policy pgen`` samples reference-size
controls, ``pgen-vj`` also preserves V/J usage, and ``pgen-different-v`` changes V
and junction identities. Set the policy, matching radius, replicate count and
significance family before examining outcome scores. See :doc:`cli` for a complete
command and paired-input requirements. A significant sample is enriched relative
to that null; its contributing receptors are not thereby experimentally validated.

A separate filtering-first comparison is available with ``repertoire-tcrnet``.
It runs the existing TCRnet neighbourhood test on samples and reference targets,
then flexible VDJmatch lookup. Use its raw-denominator counts, longitudinal
changes and linked assay evidence; it does not emit repertoire P-values. Keep
its filter FDR and matching scope explicit and separate from reference-null
enrichment settings.
