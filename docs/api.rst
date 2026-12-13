API reference
=============

See :doc:`tutorial` for a runnable example, :doc:`how-to` for source conventions
and offline inputs, and :doc:`score-formalism` for the default batch score.

Use :func:`vdjmatch.annotate_repertoires` for the same VDJmatch batch workflow as
``vdjmatch annotate``. :class:`vdjmatch.api.Annotator` and its module-level
:func:`vdjmatch.annotate` shortcut expose the retained in-memory fixed-scope
matching API. The submodules below cover reference access, sequence search,
calibration and table input/output. Use :func:`vdjmatch.io.read_table` to
read raw CSV, TSV, gzip-compressed text or Parquet with an optional column projection.

The batch API accepts ``epitope``, ``antigen_species``, ``mhc_a``, ``mhc_b``
and ``mhc_match`` to select a reference before scoring. See :ref:`cli-annotate`
for V-call fallbacks, matched calibration and filter semantics.
For clustering, ``vdjmatch.cluster`` provides fuzzy overlap functions,
``vdjmatch.match.cluster`` implements receptor DBSCAN, and vdjtools
handles clustering of repertoire samples.

Receptor distances and sample coverage
--------------------------------------

See :doc:`distances` for the same workflow in Python and the CLI.
These functions are available in the current checkout.

.. autofunction:: vdjmatch.receptor_distances

.. autofunction:: vdjmatch.summarize_neighborhoods

CPU budgets
-----------

``Annotator`` search methods default to ``threads=0`` (all allocated physical cores);
``threads=1`` selects serial work, and a positive count selects an explicit budget within the allocation.
The shared VDJtools resolver respects scheduler/affinity/container limits and
keeps inner native batches serial inside its sample workers. Oversized positive requests are capped at the allocated CPU count. Searches remain one native batch per population, not a query pool.
The API loads the shared runtime before Polars without importing NumPy or the
recombination model. Import the annotation API before initializing numerical
libraries in a fresh process; an existing Polars pool cannot be resized. Reference
building and searching reject an existing pool wider than the CPU allocation.

Saved reference assets
----------------------

``Annotator.from_path(path, threads=4)`` builds the index in memory from the raw
reference. ``reference_profiles`` exposes the pooled-epitope/full-pMHC class table.
``reference_index_manifest`` records the source identity and row counts.
``Annotator.latest`` follows the same procedure after fetching the verified source.
``Annotator.from_frame`` keeps anonymous references in memory.
See :doc:`cli` for the descriptive decision rules and the ``vdjmatch index`` command.

Batch repertoire annotation
---------------------------

``annotate_repertoires`` accepts a table path, directory or list of paths.
Alternatively pass ``metadata`` as a TSV path or a DataFrame with a
``path`` column and optional ``sample_id``. The runner preserves sample
and source identities and batches single or paired-chain populations. The
default compact output reports VDJmatch ranks. Pass one matching null directory per
primary locus through ``score_null_dir`` for calibrated calls with the matching
VDJdb release ZIP. ``score_target_fpr`` defaults to ``0.01``. With paired input,
``TRA.selection`` and ``TRB.selection`` report uncalibrated rankings for the
observed chains.
``threads`` also bounds the Polars pool. Set ``POLARS_MAX_THREADS`` before importing
Polars if that library has already initialized its pool; a larger existing pool
raises an error before input loading. Generated-field collisions retain input
metadata under ``input_`` prefixes.

.. autofunction:: vdjmatch.annotate_repertoires

Directional control calibration
-------------------------------

The retained directional helpers use one raw control repertoire. See
:doc:`control-calibration` for their two null hypotheses and event units, and
:doc:`score-formalism` for matched-null calibration of VDJmatch.

.. automodule:: vdjmatch.evalue.mock_reference
   :members:

.. automodule:: vdjmatch.evalue.directional
   :members:

vdjmatch.api
------------

The original ``Annotator`` API's automatic calibration derives the background
organism from the queried reference loci; mixed species or an explicit mismatch
raises an error, and missing metadata requires ``species="human"`` or
``species="mouse"``. Supplied control mappings must cover every active locus
(both TRA and TRB for paired queries); their organism is caller-owned.

.. automodule:: vdjmatch.api
   :members:
   :undoc-members:
   :show-inheritance:

Bounded native dependency
~~~~~~~~~~~~~~~~~~~~~~~~~

Candidate-only single-chain reduction requires the native
``seqtree.Index.search_batch_consume`` method, supplied by the declared
``seqtree>=1.5.2`` dependency. The API also checks the installed native method
and raises an explicit error when it is absent. Requests that retain full hit
tables continue to use the existing batch API.

Released-dependency CI verifies the native single/paired consumers, empty-axis
support and hit-list-only exact exclusion in the installed environment. These
checks concern the candidate API.

Detailed paired output
~~~~~~~~~~~~~~~~~~~~~~

``paired_candidates(..., return_hits=True)`` returns ``(detail, candidates)`` from
one reference search per chain. Detailed rows retain shared query/complex/pMHC keys
and chain metadata under ``alpha_`` and ``beta_`` prefixes. ``align=True`` adds each
chain's alignment/CIGAR fields. ``score_scale`` must be finite and positive; its
default is 400 for the bundled scoring convention. Both arguments are also supported
by ``annotate_paired``.

.. code-block:: python

   detail, candidates = annotator.paired_candidates(
       cells, cdr3a="cdr3a", cdr3b="cdr3b", align=True,
       score_scale=400.0, return_hits=True, threads=0,
   )

vdjmatch.reference
------------------

Building a reference population, and recording which one it was. Each of these was
reachable only as a private function until 3 December 2026; the private names still work.

.. automodule:: vdjmatch.reference
   :members:
   :show-inheritance:

vdjmatch.db
-----------

.. automodule:: vdjmatch.db
   :members:
   :undoc-members:
   :show-inheritance:

vdjmatch.match
--------------

.. automodule:: vdjmatch.match
   :members:
   :undoc-members:
   :show-inheritance:

vdjmatch.evalue
---------------

.. automodule:: vdjmatch.evalue
   :members:
   :undoc-members:
   :show-inheritance:

vdjmatch.aggregate
------------------

.. automodule:: vdjmatch.aggregate
   :members:
   :undoc-members:
   :show-inheritance:

vdjmatch.io
-----------

.. automodule:: vdjmatch.io
   :members:
   :undoc-members:
   :show-inheritance:

vdjmatch.cluster
----------------

.. automodule:: vdjmatch.cluster
   :members:
   :undoc-members:
   :show-inheritance:

vdjmatch.precursor
------------------

.. note::

   Precursor estimation is a separate API. Its optional dependencies are available
   with ``pip install 'vdjmatch[precursor]'``; annotation does not run precursor estimation.

.. automodule:: vdjmatch.precursor
   :members:
   :undoc-members:
   :show-inheritance:

Candidate evidence
------------------

.. automodule:: vdjmatch.aggregate.candidates
   :members:
   :undoc-members:
   :show-inheritance:

Query normalization
-------------------

.. automodule:: vdjmatch.io.columns
   :members:
   :undoc-members:
   :show-inheritance:

Legacy paired first-hit helpers
-------------------------------

These helpers retain their adaptive first-hit contract separately from the
Annotator's fixed-ball paired-reference interface. ``paired_scan`` returns
``(hits, alpha_control_costs, beta_control_costs)``. By default each hit is the
historical two-tuple ``(radius, epitope)`` and ``pvalue`` counts observation
associations; its target size ``N`` must use that same unit.

With ``include_identity=True``, a hit is the three-tuple
``(radius, epitope, (alpha_junction, beta_junction))``. ``pvalue`` then counts
distinct junction pairs at the nearest paired radius; pass a distinct-pair target
size ``N``. When selecting an epitope, compute ``N`` for that epitope's reference
set. Mixing two-tuple and three-tuple hits is rejected.

The default estimate is ``E = N * n_control_joint / (Ma * Mb)``. At the first
observed radius, count the accepted alpha and beta control hits and multiply
the counts under the independent-chain background model. With
``exclude_exact=True``, subtract exact/exact pairs from that product. Use the
same exclusion policy in the scan and reduction. The denominator contains
every control pair. Zero observed joint hits yield an empirical estimate of
zero. An unmatched query has no radius or estimate. The returned
``p_enrichment`` is ``None`` because the query selects the radius.
This reduction uses the supplied marginal hit lists directly. Historical
rule-of-three counts and the descriptive Poisson tail are available with
``legacy=True``.

.. automodule:: vdjmatch.evalue.paired
   :members: build_paired_ref, paired_scan, pvalue
   :undoc-members:
   :show-inheritance:

Experimental local-rank evidence
--------------------------------

.. autofunction:: vdjmatch.evalue.local_rank.local_rank_evidence

Curated source replication
--------------------------

:func:`vdjmatch.db.replicated` retains source provenance and complete pMHC
identity when selecting corroborated records.

Experimental V-conditioned motif evidence
-----------------------------------------

.. autofunction:: vdjmatch.match.motifs.masked_motif_scores

Measured V-loop contact weights
-------------------------------

The default ``cdr12-fmu`` geometry uses uniform CDR1 and CDR2 weights
and atlas-derived MHC contact weights for the framework. For a diagnostic
comparison, ``contact_partner=`` on
:func:`vdjmatch.match.geometry.precompute_v_loop_distances` selects
contact weights for the loops. Keep this setting with the reported distance.

.. automodule:: vdjmatch.match.contacts
   :members: contact_counts, loop_columns, column_weights, load_atlas, atlas_path
   :undoc-members:
   :show-inheritance:

Targeted kernel evidence
------------------------

.. automodule:: vdjmatch.evalue.kernel
   :members: ladder_cutoffs, kernel_ladder, select_kernel

.. autofunction:: vdjmatch.match.geometry.precompute_v_loop_distances

Reference graph morphology
--------------------------

.. autofunction:: vdjmatch.aggregate.structure.graph_profiles

.. autofunction:: vdjmatch.aggregate.structure.gene_selection_information

.. autofunction:: vdjmatch.aggregate.motif_information.motif_population

.. autofunction:: vdjmatch.aggregate.motif_information.motif_selection_information

.. autofunction:: vdjmatch.aggregate.motif_information.motif_bootstrap

.. autofunction:: vdjmatch.aggregate.motif_position.position_contrast

.. autofunction:: vdjmatch.aggregate.motif_position.generative_position_contrast

.. autofunction:: vdjmatch.aggregate.length_profile.length_histogram

.. autofunction:: vdjmatch.aggregate.length_profile.length_control

.. autofunction:: vdjmatch.aggregate.length_profile.length_summary

.. autofunction:: vdjmatch.aggregate.reference_coverage.reference_graph

.. autofunction:: vdjmatch.aggregate.reference_coverage.leiden_taxa

.. autofunction:: vdjmatch.aggregate.reference_coverage.abundance_coverage

.. autofunction:: vdjmatch.aggregate.germline_information.germline_projection_map

.. autofunction:: vdjmatch.aggregate.germline_information.iter_germline_information

.. autofunction:: vdjmatch.aggregate.paired_labels.paired_labels

Reference-null repertoire inference
-----------------------------------

See :func:`vdjmatch.api.bet` above.

.. autofunction:: vdjmatch.aggregate.bet.reference_enrichment

See :func:`vdjmatch.evalue.mock_reference.iter_epitope_mocks` above.

TCRnet-filtered repertoire counts
---------------------------------

.. autoclass:: vdjmatch.aggregate.repertoire_tcrnet.TcrnetMatcher
   :members: match

The owned reference and control indexes may be shared across samples within a
fresh cohort invocation. Filtering evidence is available as
``reference_filtering``. ``match`` returns summary counts, real hit links and
sample-filter evidence; it does not return repertoire P-values.


Bounded query ingestion
-----------------------

``vdjmatch.io.iter_rearrangement``

Use one complete sample at a time when its measured footprint is modest.
``iter_rearrangement`` provides within-sample batches for unusually large files;
it does not perform chunk-local gene imputation or deduplication. Consumers must
combine repeated clonotypes and paired identities across batch boundaries.
TCRnet requires sample-wide neighbourhood information.


Exact bulk reference-panel primitives
-------------------------------------

The ``repertoire-exact`` CLI uses checked model-specific selection
factors from vdjtools by default. ``--legacy`` preserves the compiled
uncalibrated convention. It composes these normalized-table primitives:

:func:`vdjmatch.evalue.mock_reference.compiled_reference_strata` constructs the probability strata and V/J audit.
Its default count-table path preserves the compiled Q=1 convention. The optional
``model_vj_probabilities`` argument instead accepts exact selected ``v,j,p``
marginals summing to one, with positive support, and replaces model counts.
The CLI ``repertoire-exact --selection-profile`` applies the coarse shape to joint mass
before the AA maximum and passes these selected marginals to the residual
within-V composition correction. Modern CLI defaults use calibrated global Q;
legacy reproduction is explicit.

:func:`vdjmatch.evalue.mock_reference.sample_stratified_panels` draws fresh panels.

.. autofunction:: vdjmatch.aggregate.bet.exact_reference_counts

Candidate reduction batches
---------------------------

Fixed-scope candidate reduction reuses one native population search per locus. Native
and duplicate-query expansion blocks contain at most 32 query identities. Their
expanded tables coalesce before scoring, up to 256 complete query identities or
64 MiB of queued payload. A larger complete frame is consumed directly; no query
is split or truncated. These are working-buffer bounds, not a process RSS limit.
Source observations, full pMHC identities, exact-hit exclusion and model
populations retain their existing semantics.

User-owned labeled references
-----------------------------

Use the batch API for fully annotated custom VDJmatch reference files, following
the field requirements in :ref:`cli-annotate`. The fixed-scope label API
below also supports arbitrary labels when pMHC metadata is unavailable.

``Annotator.latest()`` loads the official vdjdb-db release;
``Annotator.from_path(path)`` accepts a custom VDJdb-format reference.
``Annotator.from_labels(reference, locus="TRB")`` accepts a DataFrame,
CSV/TSV/Parquet path or ``(junction, label)`` rows. Labels are arbitrary class
names, mapped to the existing ``epitope`` output fields. ``epitope`` is also
accepted as the input target column; supplying both target columns is rejected.

Single chains require a reference locus column or an explicit TRA/TRB locus.
``(TRA junction, TRB junction, label)`` rows, or columns
``junction_aa_alpha,junction_aa_beta,label``, define genuine paired references.
The same wide junction columns work with ``annotate_paired`` without column
arguments. No sequence anchors, V/J calls, organism or MHC alleles are invented.
A sole reference locus supplies the default for otherwise untyped single-chain
queries; supplied query locus/gene fields take precedence.

Labels bypass VDJdb-specific source curation and diagnostic-profile preparation.
Invalid sequences remain reported as unsearchable reference rows. Contradictory
labels retain ambiguity. Ordinary single/paired queries retain exact hits;
``exclude_exact=True`` is an explicit evaluation/record-reliability option and
never changes the fixed model population.

CLI equivalents use ``match --reference PATH --reference-format labels`` with
``--locus TRA``/``TRB`` for untyped single-chain references or ``--paired`` for
paired queries. Label mode defaults to uncalibrated matching without assuming
species metadata. Explicit ``--evalue``/control settings retain the existing
organism and calibration validation. Existing reference selectors also apply
when the corresponding metadata is supplied; filtering precedes native indexing.
