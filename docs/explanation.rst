Read scores and decide whether to call a match
==============================================

Use ``score`` to rank evidence. With a matched ``--score-null-dir``,
``E_null`` (also ``evalue``) counts null queries whose finite maximum
reaches the observed score, divided by all null queries. A tied maximum
counts once. Unsupported queries remain in the denominator. Read
``call_status`` for the decision under the ordered cutoff. Ties abstain
even when their scores clear the cutoff. See :doc:`score-formalism`.

Which output should I read?
---------------------------

The ordinary VDJmatch selection table reports ``selected_epitope``, the selected
MHC restriction, ``score``, ``tied``, and ``selection_status``. A finite
``maximum`` records the winning score even when a tie prevents selection.
``ranked_evidence`` marks a resolved ranking. Calibrated decisions appear
separately in ``call_status``.

A tied query is reported **once per matched target**, not withheld. Which of
several equally supported peptide-MHC targets matters is the reader's question --
they may be filtering by peptide, by HLA restriction, or by how deep the reference
behind each target is -- and an annotation that answers "ambiguous" while naming
nothing cannot be filtered at all. ``selection_status`` still reads ``ambiguous``
on those rows, so a caller that wants exactly one row per query can drop them.
``maxima.tsv`` carries the same information in one row: ``target`` names a winner
only when it is unique, while ``targets`` lists every target holding the maximum,
separated by semicolons.

One peptide-MHC written at two field resolutions is **not** a tie. A target
deposited under ``HLA-B*07`` and under ``HLA-B*07:02`` is one restriction at two
levels of detail, and since the score is a function of the reference pool the two
spellings are bound to agree; the refined spelling is reported and ``tied`` stays
false. A tie therefore always means two genuinely different peptide-MHC targets.

.. list-table:: Previous kernel annotation output
   :header-rows: 1

   * - Column
     - Read it as
   * - ``selected_epitope``
     - Highest-scoring peptide for a single-chain query; inspect ties before assigning it.
   * - ``kernel_score``
     - Relative reference evidence. Larger values rank higher.
   * - ``kernel_competing_score``
     - Strongest alternative peptide's score, on the same scale.
   * - ``tied_peptides``
     - Number of peptide labels sharing the best score. More than one means ambiguity.
   * - ``selection_status``
     - Whether ranking evidence is available; ``ranked_evidence`` is not a calibrated call.
   * - ``kernel_support_share``
     - Best score divided by best plus strongest competing score. Not binding probability.
   * - ``p_null``
     - Empirical upper-tail probability of the selected score under matching null queries.
   * - ``call_status``
     - ``accepted`` or ``no_supported_match`` after applying the matching calibration.

The :doc:`tutorial` shows actual single-chain and paired input/output rows.
The :doc:`algorithms` page explains how each route produces its evidence.

Is this junction present or unusually close to the database?
-------------------------------------------------------------

Literal presence is a lookup. ``database-evidence`` separately reports the
significance of similarity to *any* valid database junction, pooling specificity
labels within the declared species and chain:

.. code-block:: sh

   vdjmatch database-evidence query.airr.tsv --vdjdb reference.zip \
     --species human --locus TRB --control control.tsv.gz \
     --scope 1,0,0,1 --threads 4 --output-prefix presence

Read ``presence.database.tsv``:

.. list-table:: Database-level diagnostics
   :header-rows: 1

   * - Column
     - Question answered
   * - ``database_exact_junction``
     - Does this complete anchor-inclusive junction occur in the database? A boolean lookup, ignoring V/J and antigen labels.
   * - ``database_exact_gene_clonotype``
     - Does a complete recorded junction/V-gene/J-gene key match? Alleles are pooled; missing or ambiguous query gene calls remain unavailable.
   * - ``database_nearest_edits``
     - How many unit edits separate it from the closest database junction within the declared search limits?
   * - ``p_reference``
     - Does this query score unusually strongly against the selected reference compared with Pgen-matched mock references?
   * - ``p_query``
     - Does this query score unusually strongly compared with same-Pgen control clonotypes searched against the actual reference?
   * - ``p_both``
     - Maximum of the two directional P-values: evidence must be unusual in both directions.
   * - ``null_query_match_rate``
     - Estimated probability that a same-Pgen control clonotype has any match within scope. This is distinct from a score tail and a posterior false-match probability.
   * - ``database_status``
     - ``matched`` means a neighbour exists within the edit limit; it is not a calibrated call. Other values report no-hit, missing/invalid sequence or species/chain mismatch.

The selected raw control supplies fresh native Pgen, event-weighted mock
reference populations and same-Pgen query draws. No calibration files are
required. Both tails include ties and all null draws, using ``(k+1)/(B+1)``;
unsupported queries receive one and invalid rows retain unavailable values.
The implementation matches one-bit log2-Pgen strata, separately by species and
chain. See :doc:`control-calibration` for the null assumptions and derivation.

``presence.epitopes.tsv`` retains supported fixed-pMHC candidates;
``presence.calibration.tsv`` records per-target/bin counts, scope, seed and
model identities. Reference evidence filters or a custom labelled table cause
both directions to be recalculated on the selected reference. A common exact
junction can have large directional P-values. Literal presence remains certain
when an exact record exists, irrespective of its significance.

The statistic is either scoped nearest distance or scoped distinct-junction
count. Explicit ``--scope`` limits substitutions, insertions, deletions and total
edits separately. These full-junction diagnostics do not calibrate the
V-loop/combined VDJmatch score, an epitope selected after looking at scores or
genuine paired recognition. Those adapters must repeat the complete procedure,
including recomputing reference-derived weights in mock databases.

The legacy ``--null-sample`` route still provides the older unconditional
``database_p`` diagnostic; it tests a different null and is not the single-control
workflow above.

Legacy frozen-score decisions
-----------------------------

Supply the frozen calibration and its original null-case table for the same
reference and complete scoring pipeline. The input selection table must have
one unique ``query_id`` per query and the score column recorded in the recipe.
For a recipe fitted with ``--score-column kernel_score``:

.. code-block:: sh

   vdjmatch apply-call-calibration annotation.selection.tsv \
     --calibration calibration.calibration.json \
     --input-manifest annotation.manifest.json \
     --null-cases calibration-cases.tsv \
     --output calls.tsv

``calls.tsv`` preserves the ranking columns and adds ``p_null``, ``E_null``,
``call_score`` and ``call_status``. The adjacent ``.null-tails.tsv`` gives the
numerator and denominator separately for every null source. The command checks
producer identity for bound recipes and the exact null-case file hash.

A recipe fitted to a column named ``score`` requires that column; a recipe fitted
to ``kernel_score`` requires ``kernel_score``. Do not rename columns to bypass a
mismatch in the underlying scorer, reference or selection procedure.

What does the P-value test?
---------------------------

For one null source, let :math:`N` be all null queries, including those with no
support, and :math:`k` the number with selected scores at least as high as the
query. Ties count against the query:

.. math::

   p_{\mathrm{null}} = \frac{k+1}{N+1}.

This is a conservative rank P-value when query and null scores are exchangeable
under the same complete procedure. With several null sources, the output takes
the largest tail probability. ``E_null = k/N`` is the empirical false-call rate
per query at that score. With several null sources, the reported rate is the largest source-specific rate. Unsupported queries
receive ``p_null = 1`` and no accepted call.

A small P-value means the selected evidence is unusual under the declared null.
It does not establish experimental binding or resolve an exact tie between
peptides. The configured cutoff controls the measured any-call rate in the
supplied calibration populations; an arbitrary score cutoff has no such meaning.

How many chance calls should I expect?
--------------------------------------

Choose the counting unit first. For detection anywhere in VDJdb, count a
query once if any label passes. At a fixed score cutoff :math:`t`, let
:math:`M_i^*` be the maximum over all eligible labels and chain axes for null
query :math:`i`, using the same search and support rules as the observed query.
For a batch of :math:`Q` null queries, the expected number of detected queries is

.. math::

   E_{\mathrm{batch}}(t)=\sum_{i=1}^{Q}\Pr_0(M_i^*\ge t).

Linearity of expectation allows dependent queries. If they share a null
distribution, estimate this count by :math:`Qk/N`, where :math:`k` of
:math:`N` null searches reach the cutoff. For example, 5 exceedances in
1,000 null searches give an estimated 10 chance detections in 2,000 comparable
null queries. This example uses one common cutoff. For matched strata, sum
the stratum-specific counts. The frozen-score output reports the per-query
rate in ``E_null``; the batch expectation above is a downstream calculation.
For a decision based on two directional tails, estimate the rate by applying
the complete decision to null queries. A sum of observed query P-values
does not estimate the number of false calls.

Paired decisions with VDJmatch and the previous kernel
------------------------------------------------------

VDJmatch ranks the full peptide–MHC target. For paired-chain annotation its primary
score uses genuine reference pairs. Separate TRA and TRB tables report
marginal evidence from the corresponding reference chain, including unlinked
observations. These tables provide rankings. The bound paired VDJmatch null bank
calibrates the primary paired decision.

For a single chain, the complete selection maximizes over restrictions within
each peptide, then over peptides. Its null must include that entire search.
Testing the chosen peptide as though it were specified beforehand changes the
question and understates selection.

In the previous ``evidence`` kernel, ``selected_linked_epitope``, ``selected_alpha_epitope`` and
``selected_beta_epitope`` remain separate. Linked evidence uses the same
reference pair. Marginal evidence includes independent same-target single-chain
references. A missing chain does not erase the available chain's evidence.

``kernel_any_axis_score`` is the maximum of those three selected scores. Its
calibration therefore includes selection across all three axes. A single-chain
or linked-only P-value cannot be substituted for that paired any-axis P-value.

Choose the matching recipe
--------------------------

A calibration belongs to its species, chain population, reference identity,
reference filtering, geometry, scorer, exact-match policy and label-selection
procedure. Ordinary annotation retains exact matches. A benchmark using
``--exclude-exact`` needs its own calibration. Restricting the candidate peptide
or HLA changes the selection question too.

If a matching calibration is unavailable, the output still supports ranking,
but it cannot supply a validated match decision. Do not turn ``kernel_score``
into a P-value by rescaling it, or substitute a component probability.

Retained methods
----------------

``match`` exposes an earlier scoring model. Its reference-count, density and
probability fields have their own definitions.
Their field definitions are in ``vdjmatch COMMAND --help``; :doc:`scoring` covers
the historical kernel and diagnostic formulas.

Benchmark interpretation
------------------------

The earlier curated kernel comparison reported higher equal-task mean average
precision than each of seven available rivals on that rival's matched task set.
The VDJmatch benchmarks use their own reference inputs, exact-hit policy and matched
endpoints. See :doc:`score-formalism` for VDJmatch evidence and scope.
