Command-line interface
======================

Use ``vdjmatch annotate --help`` for ordinary VDJmatch annotation and
``vdjmatch COMMAND --help`` for options specific to another command.
Start with :ref:`cli-annotate` for the query and reference input contract.

For the query-by-target matrix and the exposure rules used in the three experimental
assays, see :ref:`assay-score-workflow` and ``vdjmatch score --help``.

For ``annotate`` and ``evidence``, choose an output prefix whose generated files
are separate from the inputs. For example, keep ``queries.tsv`` as the input and use
``--output-prefix results/sample``. The command rejects a collision such as an
input at ``results/sample.queries.tsv`` with that prefix.

.. _cli-provenance:

Which version, which catalogue
------------------------------

``vdjmatch --version`` reports the whole stack a result depends on, not just this
package: the native search core, the ingestion and recombination models, and the VDJdb
release an unpinned run resolves.

.. code-block:: text

   $ vdjmatch --version
   vdjmatch 1.6.1
     seqtree 1.5.1
     vdjtools 5.9.3
     arda-mapper 2.38.8
     polars 1.41.2
     scipy 1.18.0
     vdjdb reference 2026-11-06

**An unpinned run resolves a fixed release, not the newest one.** ``vdjmatch update``
and ``vdjmatch annotate`` default to the tag the installed version was built against, so
the same command a month later reads the same catalogue. Three ways to change that:

.. list-table::
   :header-rows: 1
   :widths: 34 66

   * - Setting
     - Meaning
   * - ``--pin TAG``
     - Resolve that release. ``--pin latest`` opts back into the newest release.
   * - ``VDJMATCH_REFERENCE_TAG``
     - The default tag for a run that passes no ``--pin``. ``latest`` is accepted.
   * - ``VDJMATCH_CACHE``
     - Where immutable reference inputs are kept; ``--cache`` overrides it.

The data tag is deliberately separate from the package version: the catalogue and the
code are released on different days, and tying one to the other makes every cold install
fail for as long as the two are out of step.

Running without network access
------------------------------

.. important::

   The reference directory holds **downloaded release archives and nothing else**. Every
   file in it is an immutable published input, verified against the release
   ``manifest.json`` and ``SHA256SUMS`` before it is published into place. No score, no
   intermediate and no reduction is ever written there, and none is ever read back from
   there into a later run: a computed result is recomputed, every time, from the raw
   inputs. The word "cache" in the option names refers only to the downloaded inputs.

Set ``VDJMATCH_NO_AUTO_FETCH=1`` to refuse any fetch. A release already staged in the
cache is still served -- the switch refuses a download, not a cache -- so an air-gapped
host or a cluster job runs normally once the cache has been staged:

.. code-block:: bash

   # once, on a host with network access
   vdjmatch update --pin 2026-11-06 --asset primary --cache /shared/vdjmatch-cache

   # thereafter, anywhere
   VDJMATCH_NO_AUTO_FETCH=1 VDJMATCH_CACHE=/shared/vdjmatch-cache \
     vdjmatch annotate sample.tsv -o annotation

With nothing staged the command names that staging step rather than failing with a
connection error several frames down.


Unit and graded substitution costs
----------------------------------

``vdjmatch.match.geometry.graded_costs(d)`` interpolates the integer
substitution table and rounds each intermediate cost to a native integer.
By default, ``d=0`` uses VDJAM. At ``d=1``, each unequal
residue pair costs the maximum of the selected table. The named matrix
``"unit"`` supplies the constant-penalty table at the VDJAM scale.
For example,

.. code-block:: python

   from vdjmatch.match.geometry import distance_matrix, precompute_v_loop_distances

   context = precompute_v_loop_distances(species="human", matrix="unit")
   rows = distance_matrix(queries, references, query_v, reference_v,
                          species="human", matrix="unit", v_loop_distances=context)

With the unit matrix, equal-length queries, and the same resolved V allele,
the ordinary alignment distance is three times the unit substitution cost
times the Hamming distance on the **trimmed junction**. A radius of zero
matches identical trimmed junctions, while three times the unit substitution
cost allows one mismatch. The ordinary geometry separately scores aligned
V-region residues and permits a gap block when junction lengths differ.

The repertoire Hamming matcher counts mismatches on the **full junction**
and requires equal lengths. The graded repertoire matchers still use the
configured edit-count ceiling. These rules and the junction-conditioned
VDJAM alignment have different admissible pairs and distance terms.

Choosing a matching rule
~~~~~~~~~~~~~~~~~~~~~~~~

Database matching and mock-panel matching run the same geometry, so one menu
covers both. Every entry is a setting of ``--tra-matcher`` / ``--trb-matcher``
with its edit budget, and all of them are fast: the search is one batched native
call per population, so the choice costs specificity against sensitivity rather
than wall time.

.. list-table::
   :header-rows: 1
   :widths: 22 44 34

   * - Rule
     - Options
     - What it accepts
   * - Exact junction
     - ``--tra-matcher hamming --mismatches 0``
     - identical trimmed junctions only
   * - Hamming ball
     - ``--tra-matcher hamming --mismatches 1``
     - substitutions only, radius 1
   * - Levenshtein ball
     - ``--tra-matcher unit --mismatches 1 --tra-radius-factor 1``
     - one substitution **or** one indel
   * - Either, V-gated
     - ``--tra-matcher v-unit`` (and ``--match-j`` for J)
     - the same ball, plus a required V identity
   * - VDJmatch score
     - ``--tra-matcher blosum62 --tra-radius-factor 0.3``
     - the deployed substitution geometry within a normalized radius

The ``v-`` prefix adds the gene predicate without changing the distance, and a
unit radius factor below one collapses the ball to exact matching because every
non-identity edit costs at least one. Where receptors have already been reduced
to similarity clusters, matching a cluster representative is the same menu
applied to the reduced population. ``tests/unit/test_matching_settings.py`` pins
each budget and ``tests/unit/test_graded_limits.py`` pins the two substitution
limits.

.. _pgen-class-rule:

Estimating generation probability: allow one mismatch
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

``--pgen-mismatches`` selects the probability class the mock panels are matched
on: ``0`` is the exact-junction probability, ``1`` the inclusive Hamming-one
mass summed over the model's V and J.

**Use ``1`` unless you have a reason not to.** The exact-junction probability of
a single amino-acid junction is so small that at any realistic sequencing depth
the sequence itself is never expected to recur, so an exact-junction histogram
puts most of a reference panel into strata that no observed repertoire can
populate, and the mock panels drawn to match those strata are matched on a
quantity the data cannot carry. The inclusive Hamming-one mass is the quantity
a repertoire actually samples at typical depth, and it is also the quantity a
one-mismatch search accepts, which keeps the null in the same class as the
search. Matching the Pgen class to the search radius is the default rule of
thumb; departing from it is a deliberate choice that should be reported.

The inclusive class is more expensive to compute, so it is prepared once and
reused through ``--pgen-features`` / ``--pgen-features-tra`` rather than
recomputed per run.

The output includes exact marginal counts ``D_tail_n`` and ``K_tail_n``.
For exact ranking across candidates, use Python's ``fractions.Fraction``
and sort by ``Fraction(int(product_numerator), int(tail_denominator)**2)``
in ascending order. Equal fractions tie. The CLI exports the counts for this
comparison. ``calibration_available`` requires both target and background
keys. Otherwise, the score and tail counts are null. When calibration is
available, a query with missing distance and zero kernel has a continuous
score of zero, ``has_evidence=false`` and ``status=no_evidence``.


vdjmatch update
---------------

Fetch and retain a latest or pinned VDJdb release input, and prepare its adjacent
native index and epitope/pMHC profiles for CLI and API use.

.. code-block:: bash

   vdjmatch update --asset default --cache reference-inputs
   vdjmatch update --pin YOUR_RELEASE_TAG --asset legacy --cache reference-inputs

.. list-table::
   :header-rows: 1
   :widths: 30 70

   * - Option
     - Meaning
   * - ``--asset``
     - ``default``, ``primary``, ``legacy``, ``slim``, ``full`` or ``airr``;
       select a role or legacy projection supplied by the release.
   * - ``--cache``
     - Directory retaining downloaded immutable reference inputs.
   * - ``--pin``
     - Exact release tag (including historical date tags); omit to resolve latest.
   * - ``--force``
     - Fetch the requested release again.

Release manifests select ``primary`` for ``default`` and the declared legacy or
AIRR role for explicit requests. Additional bundle roles do not change this
selection. Text tables may use ``.txt.gz`` or ``.tsv.gz``; fetched legacy tables
retain their compressed filename. Historical Hugging Face fetches also retain
the source gzip bytes; existing verified plain-file caches remain readable.
A plain and compressed copy of the same table
in one directory or archive is rejected as ambiguous.

vdjmatch index
--------------

Prepare a fetched or custom reference using the annotation ingestion rules.
No query repertoire, Pgen model or external control is required.

.. code-block:: bash

   vdjmatch index --threads 4
   vdjmatch index --vdjdb reference.tsv --threads 4
   vdjmatch index --vdjdb reference.zip --species HomoSapiens --threads 4

The printed sibling directory ``REFERENCE.vdjmatch/IDENTITY/`` contains saved
native indexes, normalized observations, ``profiles.tsv``, ``profiles.parquet``,
``joint-profiles.tsv``
and a checksummed manifest. Unchanged references reopen these assets without
rebuilding or reclassifying. Source bytes, filters, implementation and native
format determine identity; incomplete or corrupt assets rebuild from the source.
The reference's parent directory must be writable. ``Annotator.from_path`` and
``match`` also prepare these assets automatically. ``annotate`` scores its
reference directly without preparing unused profile sidecars. ``index`` and
``update`` accept ``--threads 0`` (default) for all allocated physical cores.

Use ``reference-profiles`` for a fresh scientific classification rebuild:

.. code-block:: bash

   vdjmatch reference-profiles --vdjdb reference.zip --threads 4 --output-prefix fresh

For the breadth of the entire observed motif catalog, use the standalone command:

.. code-block:: bash

   vdjmatch motif-depth --vdjdb reference.zip --depth 100 --depth 10000 --output-prefix depth

For each species, locus and peptide, the sample consists of distinct junction/V-gene
keys from curated observations. A catalog entry is a resolved V gene and one exact
three-residue motif in the junction core after trimming three residues from each
end. Repeated windows count once per key. Unresolved V calls remain in the sample
denominator. The expected number of catalog entries encountered is the sum of their
hypergeometric detection probabilities. Entries can overlap. An empty estimate
marks a requested depth beyond the available keys. Catalog membership describes
sequence patterns and does not establish specificity or enrichment.

The column ``expected_90pct_depth`` gives the smallest number of keys for which
the expected number of different entries recovered reaches 90% of the catalog.
Individual samples at that depth can recover fewer entries.
The column ``guaranteed_catalog_depth`` gives the smallest sample containing
every entry for every possible draw of that size. For a nonempty catalog this is
the number of keys minus the carrier count of its rarest entry plus one.
Both depths are zero for an empty catalog.

For the selected motif in ``reference-profiles``, add repeatable ``--motif-depth N`` to request the probability of observing
the selected V-conditioned motif in a uniform sample of N distinct
junction/V keys without replacement. The additional ``.motif-discovery.tsv``
table reports the carrier count, population size, motif identity and original
support status for both motif catalogs. An unavailable motif or depth larger
than the observed population gives an empty probability. The calculation
conditions on the selected motif and estimates its rediscovery within that
collection. It does not estimate discovery power or the unseen repertoire.


It reloads raw observations and rebuilds graphs and label-shuffle diagnostics
on every invocation, without reopening saved profile/index bundles. Outputs are
``fresh.profiles.tsv``, ``fresh.joint-profiles.tsv`` and a manifest with raw,
package-source and actual native hashes checked before and after calculation.
``--shuffles`` defaults to 999 (minimum 200). The shuffle count and recipe
are recorded; earlier 199-shuffle outputs remain historical comparisons.
``--species human`` or ``mouse`` selects one population; omission retains all
represented species. ``--reference-population`` defaults to curated benchmark
validity; ``all-valid`` retains all valid junction records. A new output prefix
keeps completed tables recoverable. This command does not score receptors.

Profiles retain separate species and TRA/TRB chains, at pooled-peptide and
observed full-pMHC levels. Eligibility requires at least 30 valid source records;
distinct-junction count is shown alongside. Classification tests two information
axes: V-usage KL and enriched core 3-mer presence conditional on V. The core trims
three residues from each end of the full junction. Each motif is counted once
per junction/V key; overlapping motifs are not added as independent evidence.

The reference itself supplies the noise comparison: 999 fixed label shuffles
(seed 0). Whole key-membership vectors shuffle globally for V usage and within
V for the motif test, preserving each target's V composition in the latter.
The strongest motif is selected again inside every shuffle. Each axis requires
a Monte Carlo tail probability at most 0.005 and positive information above the
null mean. The two tests give a per-profile error bound of 0.01 under their
respective exchangeability nulls. This is not a database-wide guarantee or
binding-score calibration. See :doc:`algorithms` for definitions.

The decision leaves are ``v_and_motif``, ``v_only``, ``motif_only`` and
``no_supported_axis``. Missing V calls are imputed once per original distinct
junction/V key from resolved-gene frequencies within the same species/locus,
using a fixed seed0 stream independent of epitope labels. Original calls, key
identities and unresolved-key counts/fractions are retained; imputation never
merges original keys. A wholly unresolved population uses one neutral missing
category, providing no invented V-usage signal. Missing V does not veto classes.
Insufficient source records, fewer than two distinct junctions and missing
other-peptide background remain explicit.
The selected motif's observed counts, raw/excess bits, null mean/maximum and
Monte Carlo tail are included alongside each decision. V concentration and
neighbour density remain descriptive, without a binary concentration/enrichment
class flag. A small supported effect need not provide
useful binding prediction, and these classes do not change the scoring default.

``length_database_kl_bits`` and ``length_database_js_bits`` describe each
eligible target's exact length law against the complete same-species/locus
database junction/V-key population. They add no support test or class switch.
The separate control-based ``reference-structure`` length fields use
junction/V/J keys and identify their control denominator explicitly.
``joint-profiles.tsv`` retains both marginal classes, each chain's valid
record count and eligibility, and ``any_chain_motif_supported``. A supported
chain suffices; false plus unknown remains unknown. The table marks whether
both chains are observed and eligible, without asserting physical pairing.

The separate ``full20_profile_class`` and ``full20_motif_*`` fields replace
the core motif feature set with the union of full20 3-mers and 4-mers with
one X at each possible position. The three-residue terminal trim is unchanged.
Maximum selection over the entire union repeats inside every one of the
999 V-conditional label shuffles. Its per-axis cutoff is also 0.005. This
alternative preserves the original core3 class and does not combine the two
motif tests into a larger family with the original error bound. Joint profiles
also export ``any_chain_full20_motif_supported``.

Neighbour enrichment is ``(w/Pw)/(b/Pb)``. ``w`` counts unordered distinct
within-target Levenshtein-one pairs; ``b`` counts target-to-background pairs.
``Pw`` and ``Pb`` count nonidentical pair opportunities with length difference
at most one. Background is the distinct-junction union annotated to any other
peptide in the same species/chain, including shared-label junctions. Exact pairs
contribute to neither count nor opportunity; exact sharing is reported separately.
Source duplicates do not increase graph or V-key evidence.

The table also reports the fraction of distinct target junctions with a
within-target neighbour. Missing background, no neighbour evidence or inadequate
coverage remains explicit. These classes describe reference structure; they do
not fit assay labels, select a scoring default or supply binding probabilities.
Pooled modal MHC annotations are distinct from actual full-pMHC profiles;
unlinked chains do not create a paired-receptor class.

.. _cli-annotate:

vdjmatch annotate
-----------------

Ordinary annotation uses VDJmatch for human and mouse TRA, TRB and paired-chain
queries. It writes ``.queries.tsv`` with input identities and dispositions,
``.selection.tsv`` with ranked evidence and ``.manifest.json`` with run and
reference provenance. Supply a matching null bank to add calibrated calls.
See :doc:`score-formalism` for the score definition.

``.queries.tsv`` holds exactly one row per query. ``.selection.tsv`` holds one row
per query **per selected target**: where several pMHCs carry equal support the query
appears once for each of them, because which of them matters is the reader's question
-- they may be filtering by peptide, by HLA restriction, or by how deep the reference
is -- and an annotation that answers "ambiguous" and names nothing cannot be filtered
at all. Those rows carry ``selection_status`` ``ambiguous``, so a caller that needs one
answer per query can drop them or keep the first.

.. code-block:: bash

   vdjmatch annotate sample.tsv --threads 4 -o annotation
   vdjmatch annotate airr_directory/ --threads 4 -o cohort
   vdjmatch annotate --metadata samples.tsv --vdjdb reference.zip --threads 4 -o metadata_cohort
   vdjmatch annotate mouse_pairs.tsv --species mouse --locus paired --threads 4 -o mouse_pairs

The reference is fetched automatically unless ``--vdjdb`` supplies an offline
table or archive. Use the primary or legacy VDJdb asset when the AIRR asset
lacks receptor species metadata. Metadata has ``path`` and optional
``sample_id``. Relative paths resolve beside the metadata TSV. Directory
discovery accepts TSV, CSV, text, gzip and Parquet repertoire tables with
unique sample names.

For a custom VDJmatch reference, provide species, junctions, resolvable V calls,
and complete ``epitope``, ``mhc_a``, ``mhc_b`` and ``mhc_class`` fields.
Provide paired references as wide rows or link long TRA and TRB rows with
``pair_id``. Paired VDJmatch also reports single-chain evidence for observed
TRA and TRB chains.

The example files include a synthetic reference and query table. From a
source checkout, run:

.. code-block:: bash

   vdjmatch annotate examples/inputs/cohort/sample_a.tsv \
       --vdjdb examples/inputs/reference.tsv --locus TRB --threads 1 -o results/custom

Input uses anchor-inclusive ``junction_aa`` with AIRR ``v_call`` or simple ``v``
and optional ``j`` fields. Wide pairs use ``junction_aa_alpha/beta`` and
``v_alpha/beta``, with optional ``j_alpha/beta``. Cell/pair identity takes priority
over clone linkage; clone and clonotype IDs remain distinct. Missing chains are
retained and ambiguous multiple chains require resolution before scoring.
``--locus auto`` infers populations; ``TRA``, ``TRB`` and ``paired`` select explicitly.
The command retains exact evidence in ordinary annotation. ``--exclude-exact``
filters exact hits for benchmarking; model populations, priors and graph weights stay fixed. Combine it
with the default ``--reference-population curated-benchmark`` for the manuscript
primary reference view. Use ``--reference-population all-valid`` to reproduce the
all-valid reference population. Select the historical score explicitly when
reproducing a kernel result.

Calibrated VDJmatch calls
~~~~~~~~~~~~~~~~~~~~~~~~~

Repeat ``--score-null-dir`` once for every primary locus in the run (TRA, TRB or
paired). Use the same VDJdb release ZIP, species, reference population and
exact-hit policy as the null score run. The paired tie policy defaults to the
bank's policy when a bank is supplied, and to abstention otherwise.
Set the target FPR with ``--fpr`` (default ``0.01``). Null runs retain
unsupported queries and calibrate the complete selection event for their locus.
Paired inputs also report separate uncalibrated ``.TRA.selection.tsv`` and
``.TRB.selection.tsv`` evidence for the observed chains.
See :doc:`score-formalism` for the commands to build and apply a null bank.

Stem4 kernel score
~~~~~~~~~~~~~~~~~~

The geometry combines threefold 3/3-trimmed junction distance, aligned V loops,
and the rounded mean of four hairpin-level costs on untrimmed junctions. All
terms use unclipped BLOSUM62 Gram penalties. Each level uses the maximum of its
two opposite-residue costs; the stem is not multiplied by the matrix maximum.

For target population size ``N``, shell counts ``dn(t)``, same-V shell counts
``dv(t)`` and other-peptide cumulative counts ``m(t)``, the score is
``sum_t exp(-t/h) * (0.25*dn(t) + 0.75*dv(t)) / (1+m(t)) / N``.
Here ``h = 22.5 * Pmax`` and ``Pmax`` is the maximum substitution penalty.
The fixed ladder contains 90 inner intervals to ``h`` and 62 outer intervals
through ``100 * Pmax``. Empty target/control populations remain unavailable.
Kernel ``n_reference`` and ``n_control`` columns count through this full ladder
reach; the manifest records their cutoff.
Explicit peptide/MHC selectors restrict targets while retaining the full
other-peptide reference background. By default every full peptide–MHC target
is scored; query assay labels are ignored.

Compact kernel output includes query dispositions, selection TSVs and a manifest.
Every eligible target is scored; restrictions of each peptide are reduced before
retaining the winner, strongest competing peptide, score ties and exact-label
ambiguity. Tables retained in memory grow with query count rather than the
query-by-target product. ``vdjmatch evidence`` additionally writes candidate and
full all-label enrichment TSVs for continuous accuracy or detailed inspection.
The advanced ``evidence`` kernel route enables compact output with
``--selection-only``; its default detailed exports remain unchanged.
``evidence --evidence-only`` exports all-label enrichment, selection and query
dispositions (plus linked and full-reference marginal evidence for pairs), while
omitting candidate distance matrices. It requires uniform ``vdjdb-other`` kernel
scoring with non-null peptide targets and excludes other diagnostic reducers.
Scores and fixed models are
identical to detailed output; this option adds no calibration. Add
``--gzip-evidence`` to write enrichment and paired-evidence as ``.tsv.gz`` with
native gzip level1; query dispositions and selection remain plain TSVs.
Selection pools restrictions of one peptide, retains score ties and conflicting
exact-label ambiguity, and reports winner/(winner+strongest other peptide) as
``kernel_support_share``. Kernel scores and shares are relative evidence. Use
``calibrate-calls`` with matching whole-selection null scores before making a
false-call recommendation; component calibration does not transfer.

Paired runs emit linked alpha+beta evidence and separate ``.TRA``/``.TRB``
outputs using all compatible single-chain references, including unlinked ones.
``vdjmatch evidence`` writes ``.paired-evidence.tsv``, which keeps those three scores
together. Selection reports
three component labels/statuses and ``has_support``; missing linked references
cannot veto a supported marginal. There is no inferred joint probability.

The diagnostic routes remain in ``evidence``; see its installed ``--help``.
None of them is an option to weigh against the VDJmatch score. The original PSSM-density scorer was a command of its own until
1.4.0, which retired the surfaces that only reproduced an arm the deployed score
does not use; it is in git at 6a69e91d. Enrichment exports all/V-weighted/
same-V-only ladder scores with bounded and rare-control denominators. These
diagnostic routes need calibration of their complete selection procedures.
``--kernel-scorer`` selects ``v-bounded`` (default), ``all-bounded``,
``vonly-bounded``, ``v-rare``, ``all-rare`` or ``vonly-rare`` for selection.
Historical V-similarity ratios are also precomputed per invocation, preserving
query/reference direction and the original unknown-gene behavior.
Mixed compact single/paired cohorts share marginal chain searches; the V-loop
tables are prepared once for the cohort. ``--v-regions cdr12`` retains the
``vcdr12`` diagnostic, omitting only CDR2.5. Its recorded geometry also uses
``--stem-depth 0 --junction-ends trim3``.
Default geometry retains CDR1, CDR2 and CDR2.5. Calibration belongs to the entire
selected geometry and scorer.
The matrix extras are ``--distance-matrix pam250``, ``mj`` and ``vdjam``;
their recorded geometries use ``--stem-depth 0 --junction-ends trim3``.
They retain unclipped Gram penalties and use the same matrix units for V loops,
junctions, gaps and the ladder.
For explicit matrix comparisons, ``--distance-matrix COSTS.tsv`` accepts the
existing ``aa.1``, ``aa.2``, ``cost`` table format. Its hash is recorded.

``--position-weighting significance-trimmed`` selects the recorded ``sig``
geometry with ``--stem-depth 0 --junction-ends trim3``.
These require compact output.
The full-junction profile is restricted to the retained window, normalized to
mean one and rounded to integer weights; the junction component is floored
before V-loop and stem addition, independently for each paired chain.

``--geometry-extra`` selects the fixed retained ``flank``, ``framev``,
``framemid``, ``framej``, ``freegap``, ``jw``, ``stem4j``, ``jlen``, ``vjlen``,
``norm``, ``jnorm``, ``sw`` or ``nw`` recipe. Each sets its matrix, trim3 ends
and stem term and requires compact uniform full-alphabet kernel output with
all V regions. J recipes compare literal J families after removing allele
suffixes; length recipes use full-junction length. Local/global alignment uses
the native affine implementation. Frame recipes retain their historical
callback ordering. The historical ``norm``/``jnorm`` denominator includes the
pre-exclusion same-V target count; exact-excluded runs therefore reproduce that
diagnostic with the fixed model population. Calibrate each geometry separately.

vdjmatch match
--------------

.. code-block:: bash

   vdjmatch match [options] SAMPLE [SAMPLE ...]

The command preserves query identities and reports all peptide–MHC candidates.
It requests background calibration by default; ``--no-evalue`` selects uncalibrated
ranking. Reference and background loading errors propagate.

.. list-table::
   :header-rows: 1
   :widths: 30 70

   * - Option
     - Meaning
   * - ``-o, --output-prefix``
     - Output path prefix.
   * - ``--vdjdb``
     - Local reference ZIP, extracted directory or supported table; omit to fetch latest.
   * - ``--asset``
     - Reference role/projection: ``default``, ``primary``, ``legacy``, ``slim``,
       ``full`` or ``airr``.
   * - ``--cache``
     - Location for immutable downloaded reference inputs.
   * - ``--pin``
     - Specific release tag.
   * - ``--species``
     - Reference species filter; default ``HomoSapiens``.
   * - ``--scope``
     - Maximum substitutions, insertions, deletions and total edits;
       default ``1,0,0,1``.
   * - ``--matrix``
     - Bundled ``vdjam`` scoring or ``none`` for unit costs.
   * - ``--min-score``
     - Minimum database confidence score, separate from search/ranking scores.
   * - ``--input-format``
     - Source convention selector ``auto``, ``airr``, ``legacy`` or ``custom``.
   * - ``--sequence-convention``
     - ``junction`` declares anchor-inclusive sequences in ambiguous custom tables;
       it cannot convert a bare AIRR CDR3 into a junction.
   * - ``--paired``
     - Read linked TRA/TRB rows and require same-reference-complex paired evidence.
   * - ``--link``
     - Source linkage column for paired rows, such as ``cell_id``.
   * - ``--match-v`` / ``--match-j``
     - Require matching V/J genes. Supply gene-labelled raw ``--control`` tables
       for calibration, or use ``--no-evalue``. Sequence-only controls cannot
       calibrate these predicates. Paired matching rejects
       both flags until chain-specific V/J predicates are supported.
   * - ``--no-evalue``
     - Use explicitly uncalibrated ranking without requesting a background.
   * - ``--no-align``
     - Omit per-hit alignment and CIGAR computation for single-chain and paired output.
   * - ``--threads``
     - Native sequence-search threads; default ``0`` resolves the job allocation
       before execution. ``1`` selects serial operation. This does not reconfigure an already initialized Polars thread pool.

Output
~~~~~~

For each sample, ``match`` writes TSV tables for detailed hits, all candidates,
per-query calls, descriptive summaries and ingestion diagnostics, plus a JSON
manifest. The manifest identifies reference inputs, software, filters, source
convention and resource settings. Sample identities determine output names;
colliding names are rejected rather than overwriting another sample.

The hit table retains independent reference observations and their metadata.
Paired hits are detailed same-complex alpha/beta observation matches, with chain
metadata and optional alignment fields prefixed ``alpha_`` and ``beta_``. Paired
candidates are reduced separately from those observations using distinct junction
pairs; the hits table is not a copy of the candidate table. Both come from the same
reference searches.
Candidates retain competing peptide–MHC restrictions, ranking scores and any
requested background evidence. Calls retain invalid and unmatched rows with
explicit statuses. Ingestion diagnostics state input, missing, invalid, retained
and dropped row counts. Summary counts describe matches; they are not sample-level
statistical enrichment tests.

See :doc:`explanation` for counting units and :doc:`how-to` for paired/custom input
examples. ``score``, ``vdjdb_score``, NED, ``E`` and ``p_enrichment`` represent
separate quantities; none is a posterior specificity probability.

``vdjmatch precursor``
----------------------

T-cell **precursor frequency** and unseen-junction diversity for a set of TCRs — how much
repertoire mass can see an epitope. Needs the optional extra::

   pip install 'vdjmatch[precursor]'

.. code-block:: console

   $ vdjmatch precursor --vdjdb -o precursor.txt              # every VDJdb epitope, both chains
   $ vdjmatch precursor --vdjdb --min-junctions 10 -r 2       # well-sampled epitopes, radius 2
   $ vdjmatch precursor tcrs.tsv --group-by epitope --locus TRA
   $ vdjmatch precursor --vdjdb --q 9.41 --n-eff 1e8          # calibrated F, plus P(>=k precursors)
   $ vdjmatch precursor --vdjdb --species MusMusculus --organism mouse   # mouse (auto-picks arda)

.. warning::

   Sequences must be **junctions** (Cys104…Phe/Trp118 inclusive), not IMGT CDR3s — VDJdb's column
   is named ``cdr3`` but holds junctions. An anchor-stripped CDR3 scores exactly ``0.0`` with no
   error, so it is dropped and counted in ``n_dropped`` rather than silently scored.

.. note::

   **Where the method is described.** The estimator, benchmarks and paper are
   available in separate repositories:
   `repseq/2026-precursor-freq <https://github.com/repseq/2026-precursor-freq>`_ (benchmarks, result
   tables and measured naive precursor frequencies) and
   `repseq/2026-precursor-freq-ms <https://github.com/repseq/2026-precursor-freq-ms>`_ (the
   manuscript). The :doc:`compendium` lists 147 published rows from 14 source
   publications tracing to 31 originating laboratories.

.. note::

   **Which model set.** ``--source`` selects a bundled model family, and the choice matters more
   for a mass over a *set* than for scoring one sequence, because a junction whose ``Pgen`` is
   exactly zero contributes nothing and raises nothing.

   ``olga`` (default)
      A bit-faithful import of OLGA's published models — ``Pgen`` matches OLGA's own to machine
      precision. Human, seven loci. Faithful includes faithful to OLGA's deletion-bin grid, on which
      an allele shorter than the grid carries probability on trims it cannot reach; **5.7% of human
      TRA junctions in VDJdb score exactly zero** as a result, and for some epitopes it reaches 13–15%.
   ``isalgo``
      Current gene-level fits for seven human loci and mouse TRA/TRB/IGH/IGK/IGL.
      ``learned`` and ``arda`` are compatibility aliases to these same weights.
      Mouse TRG/TRD are unavailable and fail explicitly.

   The legacy ``olga`` default aliases ``olga-legacy`` for historical reproduction.
   Historical learned/ARDA fits had 270/52,363 and 19/52,363 zero-Pgen human TRA
   junctions respectively, and two zero-Pgen human TRB junctions each. The old
   mouse ARDA TRA/TRB fits had no zero-Pgen junctions in that accepted cohort.
   These recorded results describe the original weights, not the current alias
   targets; historical reproduction requires the pinned original parameters.
   The ``n_zero_pgen`` output reports the observed loss per group and warns
   above 1% overall.

.. note::

   ``--species`` selects the **records**, ``--organism`` selects the **model**, and they have to
   agree. Scoring mouse junctions against the human recombination model does not error and does not
   produce zeros — it returns a plausible number for every group, a median 0.157× of the right
   answer with an 11× spread across epitopes, so the ranking is wrong too. That mismatch is
   therefore refused. Mouse models use ``isalgo`` (also selected by the ``arda`` alias), which ``--organism mouse``
   selects for you.

.. list-table::
   :header-rows: 1
   :widths: 30 70

   * - Option
     - Meaning
   * - ``--vdjdb``
     - score VDJdb itself instead of an input file (with ``--table`` / ``--pin`` / ``--species`` / ``--mhc-class``)
   * - ``--group-by``
     - column to group by; one output row per group (e.g. ``epitope``)
   * - ``--chain-col``
     - locus column; each chain is scored with its own recombination model
   * - ``--capture-col``
     - capture-unit column (e.g. ``reference_id``) enabling the unseen-species estimate
   * - ``-r`` / ``--radius``
     - neighbourhood radius in substitutions (default ``1`` — part of the estimator, not a knob)
   * - ``--alpha``
     - cognacy retention per edit (default ``0.1``, Mayer & Callan 2023)
   * - ``--q``
     - selection constant; ``1`` = uncalibrated raw mass. ALICE's published TRB value is ``9.41``
   * - ``--n-cells`` / ``--compartment``
     - pool size and the fraction the restriction addresses, for the expected precursor count
   * - ``--n-eff``
     - independent rearrangements; switches on ``P(>=k precursors)`` and the seen/unseen counts
   * - ``--selection``
     - depth factor for the occupancy counts: a float, or ``auto`` for the measured per-chain
       values (TRB 4.62, TRA 1.07). These differ and are not pooled
   * - ``--min-junctions``
     - skip groups with fewer distinct junctions

Output
~~~~~~

One tab-separated table, one row per group. Key columns:

- ``n_dropped``, ``n_zero_pgen`` — junctions rejected by the anchor check, and junctions that
  passed it and still scored ``Pgen`` exactly zero. The second is a property of the model set, not
  of your input (see the note above); both contribute nothing to any mass, so a large count means
  the totals in that row are short.
- ``pgen_log10_span``, ``top1_share``, ``top10_share`` — how far the cognate set's generation
  probabilities spread, and how concentrated the sum is. A mean is the wrong summary here.
- ``naive_sum``, ``union``, ``overlap`` — the per-sequence ball masses added up, the exact union,
  and the share of the naive sum that double-counting would have invented.
- ``retained``, ``F``, ``cells`` — the shell-weighted estimate, the calibrated frequency and the
  expected precursor count at ``--n-cells``.
- ``lambda``, ``p_ge_1``, ``p_ge_10`` — Poisson precursor probabilities (needs ``--n-eff``).
- ``S``, ``n_seen``, ``n_unseen``, ``seen_fraction`` — the occupancy model (needs ``--n-eff``):
  the effective cognate-set size, how many of its clonotypes a repertoire of that depth shows, and
  how many it does not. ``n_seen`` **saturates**, so a cognate set concentrated on a few high-``Pgen``
  junctions is exhausted at shallow depth while a broad one keeps accumulating.
- ``n_ball``, ``n_unseen_ball``, ``unseen_ball_mass`` — the raw neighbourhood census, unweighted by
  cognacy and independent of depth.
- ``n_unseen_ht``, ``unseen_ht_mass``, ``rarity_ratio``, ``richness_reliable`` — the
  Horvitz–Thompson extrapolation. Read the **mass**; the count diverges in the tail and
  ``richness_reliable`` says when that is happening.

Reference selectors
-------------------

Repeat ``--epitope``, ``--mhc-a``, ``--mhc-b``, ``--reference-id``,
``--exclude-reference-ids`` or ``--evidence-type`` to filter the reference.
Values within a selector are alternatives; selectors combine conjunctively.
Study exclusions are explicit and recorded in the manifest.

For AIRR reference exports without species metadata, use ``--species any``.
Calibration then requires ``--control-species human`` or ``mouse``; alternatively
select ``--no-evalue`` for uncalibrated ranking.

For a fresh raw-input run, use ``--fresh-control``. Human TRB is bundled; other
loci require ``--control TRA=control.tsv`` or ``--control TRB=control.tsv``.
Supplied tables explicitly declare junctions from that locus and control species.
Controls are rebuilt once and their raw hashes/counts enter the manifest; supplied
mappings must cover every active locus. No persisted search index is reused.

``--exclude-exact`` punctures zero-edit target and control hits before candidate
reduction in single-chain mode. It preserves reference/control population sizes.
In paired mode it removes only the exact/exact junction pair; an exact alpha
with a neighbouring beta, or the reverse, remains evidence. Target counts use
unique accepted junction pairs, while detailed output preserves accepted source
observations. Reference pair population sizes remain unchanged.

Paired exclusion reports empirical Cartesian ``n_control_joint = na*nb - za*zb``
and ``E_raw`` with ``p_poisson_raw``. Here ``na,nb`` count accepted chain controls
and ``za,zb`` their exact query memberships. Controls must contain unique
junctions. The reported ``E`` uses a symmetric upper bound from four one-sided
Clopper–Pearson marginal category bounds, applied at all counts with total failure
budget ``delta=1e-6``. ``p_enrichment`` is
``min(1, delta + BinomialSF(n_hits-1, n_reference, p_upper))``; this differs from
the default paired Poisson calibration. The calibration label is
``paired_independent_joint_punctured_binomial_bound``. ``rule_of_three`` is false
for this method; ``finite_control_delta`` identifies its bound budget.

This is model-conditional: the query and search predicate are fixed, marginal
control categories and target pairs are IID, background chains are independent,
and controls are independent of targets. Deduplicating raw controls does not
establish IID sampling. Neither this bound nor its tail guarantees unconditional
calibration for biological repertoires, estimates natural chain co-occurrence,
or reports posterior specificity confidence. The manifest records these
assumptions and the fixed budget. Default paired matching without exclusion
retains its existing independent-chain Poisson calculation.

``--verbose`` reports coarse native search stages and per-sample timing/resource
information. It keeps one native query batch per locus; it does not split the batch
to render a progress bar.

Global first-hit calibration
----------------------------

``first-hit`` exposes the existing adaptive first-hit calculation against the
whole selected reference. It reports enrichment relative to a raw control;
this is distinct from peptide–MHC specificity confidence.

.. code-block:: bash

   vdjmatch first-hit sample.tsv --vdjdb vdjdb.txt --locus TRB \
     --scope 5,2,2,5 --min-refs 2 --exclude-exact --threads 4 \
     --output-prefix results/first_hit

The command writes ``.evidence.tsv`` with one row per original query, including
invalid and no-hit rows, and ``.manifest.json`` with input hashes, software
versions, selection counts and resources. Target/control counts use unique
junctions; query identity and abundance remain separate. ``--min-refs`` selects
reference clonotype/epitope combinations supported by distinct studies.

Human TRB uses the raw control bundled with seqtree. Other species/loci require
``--control`` with a matching raw junction repertoire. Every invocation builds
fresh target and control indexes and sends one native query batch to each.
AIRR inputs require ``junction_aa``. Default threads are one.

Sequence batch search
---------------------

``search`` exposes native amino-acid matching for reproducible graph and scaling
calculations. It preserves original query/reference row positions, including
duplicate sequences, and builds a fresh index for one native query batch.

.. code-block:: bash

   vdjmatch search queries.tsv --reference reference.tsv \
     --sequence-col junction_aa --scope 1,1,1,1 --threads 4 \
     --same-key-col v_call --output-prefix results/search

Outputs are ``.pairs.tsv``, ``.counts.tsv`` and ``.manifest.json``. Pair rows report
``query_row``, ``reference_row``, score and available edit counts. ``--counts-only``
omits pair rows; counts include reference duplicates. ``--same-key-col`` requires
equal non-null keys in both tables and filters hits before output construction
and positional rescoring. It does not reduce the native candidate search memory.
``--exclude-exact`` removes sequence identities. Generic amino-acid columns are
accepted; this command does not infer receptor locus or CDR3/junction conventions.

``--engine seqtm`` enforces individual substitution/insertion/deletion caps.
``--engine seqtrie`` uses only the total unit-cost radius and reports null edit
decomposition. Matrix scoring requires seqtm: choose ``none``, ``vdjam`` or
``blosum62``. Scores follow the selected matrix's integer cost units.
``--position-significance`` requires an explicit matrix and zero indel caps;
it performs one unit-cost candidate search, then vectorized rescoring using the
existing end-anchored positional model and integer weights
``max(1, round(100 * significance_weight))``. These weighted scores have different
units from unweighted matrix scores. The manifest records parameters, model/input
hashes, counts, software versions and separate build/search/rescoring times.

Graded neighbourhood annotation
-------------------------------

``--search-mode ball`` reports fixed edit balls through ``--max-radius``
(default 5, permitted values 1–5). ``--max-radius 3`` limits substitutions,
insertions and deletions together to three per chain and reports radii 1–3.
Unit-cost balls share one native batch at the declared maximum. Weighted scoring
uses one complete query batch per radius: its best alignment can use more edits
than the minimum-edit alignment, so a broad weighted hit cannot simply be
filtered into smaller balls. Each ball permits at most two insertions/deletions
and caps total edits at its radius. Matrix penalties rank accepted neighbours.
No global neighbour-count cap truncates the evidence. The calls table has one
row per retained query and radius; it does not select the radius with the smallest
P-value. Ball output can be large and does not include fixed-mode CIGAR strings.

.. code-block:: bash

   vdjmatch match queries.tsv --vdjdb reference.zip --search-mode ball \
     --max-radius 3 --threads 4 --output-prefix results/balls
   vdjmatch match cells.tsv --vdjdb reference.zip --paired --scope 3,1,1,3 \
     --threads 4 --output-prefix results/paired

Paired matching retains its linked-only fixed-mode default. The explicit
``--paired-marginals`` opt-in adds fixed scopes and graded balls for unit,
hard-V unit, weighted and hard-V weighted families. Each chain receives the
same declared budget; paired ball radius is ``max(edits_alpha, edits_beta)``.
The linked axis retains the existing unique-junction-pair exponential mass;
TRA/TRB axes retain existing NED ranking over all references, including unlinked
observations. Label assignment retains every positive linked maximum peptide,
falling back to the union of supported chain maxima only without linked support.
Missing/invalid partners retain their valid marginal and explicit validity flags.
Paired marginal selection requires explicit human or mouse species, even without
calibration; ``--species any`` is rejected before input loading or search.

This opt-in exports linked ``candidates``, ``TRA.candidates``, ``TRB.candidates``
and ``calls`` tables with separate continuous axes and radius labels. It retains
no detailed hit table. Linked E-values and final selection E/P fields remain null;
``uncalibrated_paired_scope_selection`` identifies the final event. Marginal
fixed-predicate calibration is reported only on its own axis and never transferred
to linked or selected evidence. Final independent-pair empirical calibration
remains required; these outputs do not establish a calibrated paired detector.
The native build must provide ``Index.search_paired_batch_consume`` with
``skip_empty``. Compatible finite-cap controls use existing histograms; custom
control adapters and other geometries can retain materialized control hits.

.. code-block:: bash

   vdjmatch match cells.tsv --vdjdb reference.zip --paired --paired-marginals \
     --search-mode ball --max-radius 3 --matrix none --match-v --no-evalue --no-hit-table \
     --output-prefix results/paired-v-unit

Both fixed and graded single-chain modes accept ``--match-v`` and ``--match-j``
with an explicitly gene-labelled raw ``--control`` table or ``--no-evalue``.
Gene matching pools allele suffixes and preserves IMGT slash-containing names;
ambiguous genes are not reduced to the first call. Missing/ambiguous genes use
label-independent observed modes (bundled model modes when no calls exist),
with original calls and imputation flags retained for every query, including no-hits.
Supplied control species/locus and known gene locus select the population before
imputation. Distinct full junctions within each gene predicate define fixed control
sizes; abundance is ignored, and exact-hit filtering does not decrement model sizes.
One native histogram batch per gene-conditioned population supplies control counts.
Reference sizes follow the identical gene predicates. Sequence-only controls remain
rejected for this calibration. Paired hard-gene predicates require the explicit
``--paired-marginals`` opt-in; their linked and selected-event calibration remains
unavailable.
These fixed-ball E-values describe expected neighbour counts, not final selected-label
false-call probabilities; final-call calibration is a separate procedure.

The experimental fixed-K annotation mode and ``--top-k`` option have been
removed from the CLI and sample runner. The lower-level
``Annotator.ranked_candidates`` research API remains available for reproducing
historical diagnostics; it is not the production annotation workflow.

The gap-block cutoff is five BLOSUM62 scale units, gap opening two units and
extension one unit, with allowed starts 3, 4, -4 and -3. Target and control use
the same predicate and exact-hit exclusion. Native dense distance buffers are
bounded to 64 MiB per query batch and reduced immediately.

These experimental components require unique sequence controls. Paired input,
V/J restrictions, matrix overrides and disabling controls are rejected. They do
not implement germline-loop calibration or establish improvements over existing
results. Use their labelled output tables to evaluate both geometries on the
same observations before developing a combined score.


Native junction/V-loop distances
--------------------------------

Experimental background enrichment
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

For single-chain declared-target comparisons, add ``--targets-from-sample
--background real --control RAW_TABLE`` to ``evidence``. The same
control-table interface supports ``--background generative``; this flag declares
its origin and does not generate sequences. ``--background vdjdb-other`` builds
controls from other-peptide annotations in the selected species/locus reference,
without a separate control file. Other MHC restrictions are retained in that
background. A key annotated to both the target and another peptide remains in
the other-peptide population through its other annotation.

The control table must provide full ``junction_aa`` and V calls (legacy
junction columns are accepted only outside AIRR). Present species/locus columns
are filtered; without them the caller declares those properties. Reference and
real-control counts use distinct full-junction/resolved-V-allele keys, ignoring
abundance. Generated controls retain every eligible draw, including repeated
keys, to preserve their empirical generative mass. Ambiguous
V calls remain unavailable. ``--exclude-exact`` removes every full-junction
identity from counts and population sizes on both sides.

The additional ``OUT.enrichment.tsv`` exports ``n_reference``,
``reference_population``, ``n_control``, ``control_population``,
``reference_weight``, ``control_weight``, ``expected_count`` and
``enrichment=reference_weight/expected_count``, where
``expected_count=reference_population*(control_weight+0.5)/(control_population+1)``.
With the default ``--neighbour-weighting ball``, weights equal ball counts.
With ``--neighbour-weighting linear`` and a positive radius, each receptor
contributes ``max(0,1-distance/radius)``. Counts and weights are reduced in
one native traversal; boundary matches count but have zero weight.
The manifest states the kernel and smoothing contract; ``zero_control_weight``
distinguishes zero weighted support from ``zero_control_hits``.
Empty populations produce null enrichment with ``empty_population`` status;
zero control support is reported separately. This is a regularised ranking
statistic, with no P-value or confidence calibration.

Use ``--junction-ends trim3`` for symmetric end exclusion or
``--position-weighting significance`` for the complete empirical flank/core
profile. They cannot be combined. The profile is quantised to 0.01, with a
minimum 0.01; it is not a gene-specific NDN boundary model. The existing candidate
minimum distances/counts retain their unweighted comparator geometry. The
manifest distinguishes that output from the new enrichment geometry. It also
records control loading, count-batch wall time (including Python adapter
preparation), and total enrichment-stage wall time; these are separate from
the complete command wall time. Paired ``--background vdjdb-other`` is supported
with uniform positional weights. It uses the summed alpha/beta distance to each
linked pair, distinct full-pair/V-allele keys and exact exclusion only when both
full junctions match. The paired enrichment IDs map through ``OUT.queries.tsv``
to the original ``pair_id``. Real/generated paired backgrounds remain rejected;
independent chain products are not a joint null.


``--stem-depth`` adds the joint V--J hairpin stem term to the junction distance.
The CDR3 loop folds as a hairpin, so junction position ``i`` sits opposite position
``L-1-i``; a stem level is that pair, and a level counts as conserved only when
**both** of its residues are conserved, so the two residue costs combine as a
maximum rather than a sum. The term is evaluated on untrimmed junctions, which is
why it adds information the trimmed alignment cannot see, and it uses the same
substitution table selected by ``--distance-matrix`` as the junction alignment
and V loops. The VDJAM geometry uses bounded substitution costs; targeted annotation uses unclipped
BLOSUM62 Gram penalties.

The default ``--stem-depth 0`` omits the terminal stem term.
``--stem-depth 4`` is the configuration selected by the four-task benchmark
objective; ``--stem-weight`` defaults to ``1.0``, which spans the same range as one
aligned residue. Depth is a declared residue count, not a per-clonotype boundary.

For ``--locus paired`` the stem is applied to **both** chains and the two terms
are summed. The distance carries one stem per chain, using the same sum as
the other paired distance terms. Per-chain benchmark views from paired sources
do not establish true linked-pair accuracy or joint calibration.

======================  =========  ===============================================
Parameter               Default    Meaning
======================  =========  ===============================================
``--stem-depth``        ``0``      stem levels; 0 omits the stem, 4 is the retained depth
``--stem-weight``       ``1.0``    weight in shared substitution-matrix cost units
======================  =========  ===============================================

Both are rejected at the command line if negative.

The stem applies to dense distances and native single/linked-pair ball counts and
linear mass. Native counts evaluate factored junction-end codes alongside the
small V-loop table, avoiding a query-by-reference offset matrix. Full junction
identity still defines exact exclusion. Python and native capability are checked
before counting.

``--junction-ends trim3`` is an experimental comparison that removes three
residues at both junction ends. The default ``--junction-ends trim32``
preserves the VDJAM geometry three-N/two-C trim. Both keep full-junction exact
exclusion and V-loop distances; paired distances use the same option on both
linked chains. The manifest records the trim and distinguishes the experimental
geometry from the native default. No confidence calibration is added.

``vdjmatch evidence SAMPLE --vdjdb REFERENCE --locus TRB --threads 4
--radius 90 --exclude-exact --output-prefix OUT`` exports minimum distance and
neighbour counts per pMHC, plus a separate query-availability table. It reproduces
the default VDJAM geometry distance: three times the trimmed, restricted-gap CDR3
distance, plus aligned V-gene CDR1, CDR2 and CDR2.5 distances. The bundled loop
models and their license/provenance are under ``resources/vloops``. Use
``--species human|mouse`` to choose the organism. Missing allele
suffixes explicitly resolve to ``*01``. Model-proven co-locus aliases resolve
uniquely without changing raw calls, including underscore spellings such as
``TRAV14_DV4*02`` for ``TRAV14/DV4*02``. The allele is preserved and must
exist in the selected organism/locus model; ambiguous calls remain unavailable. The
query table retains raw calls separately from resolved alleles, including chains
with missing junctions. Unknown alleles and junctions shorter
than eight residues remain unavailable in the query table. This command reports
distances, not specificity probabilities.

The default radius is ``22.5`` times the maximum effective substitution cost
of the shared VDJAM matrix (1453, giving radius 32692.5).
``--radius-factor`` changes that factor; ``--radius`` supplies an absolute
historical distance instead. The CDR3 gap cost is three matrix units
(currently 12); CDR3 substitutions retain weight 3 and V-loop substitutions
weight 1. Distance bins use the positive matrix-cost greatest common divisor.
Common integer matrix rescaling therefore rescales gaps, V-loop distances,
bins and the factor-derived radius together. Fractional cutoffs round down
to native units (1/200); linear weights use that same effective cutoff.
The manifest records the requested and effective radius and matrix scale.
The Python shortlist audit also derives its default radius from the selected
matrix. Stem4 reference-call radii, kernel widths and manifest units use the
prepared geometry's scale rather than independently recorded numeric constants.

``--locus paired`` accepts linked AIRR rows with ``clone_id`` and declared
TRA/TRB roles. It sums alpha and beta distances against the same linked database
receptor; ``--radius`` applies to that sum. Exact exclusion removes a reference
only when both full junctions match. Original independent marginal minima must
be computed from separate full single-chain reference pools; they are a distinct
baseline. Paired output retains missing partners and original gene calls.

Unresolved V calls use the lexically first complete co-locus loop template
from the fixed species model. The template does not depend on queries, mocks
or target labels. Original calls remain in the output with
``v_geometry_imputed`` flags (one flag per chain for paired inputs).
Distinct unresolved source keys remain distinct when their geometry coincides
with a supplied template allele. Invalid junctions and missing paired partners
retain their existing unavailable dispositions.

``--targets-from-sample`` selects compatible declared restrictions and counts
unique junction/V search keys within their union. Query status distinguishes
missing references, unavailable sequence inputs, and searches without
neighbours. Explicit ``--epitope``, ``--mhc-a`` and ``--mhc-b`` selectors support
``--mhc-match compatible``; exact selection remains the default.

The existing seqtree gap-block batch kernel computes CDR3 distances; vectorized
lookups add germline-loop distances. Single-chain distance outputs are bounded
to 64 MiB per batch; paired matrix work uses a 32 MiB budget. These allocation
bounds do not establish whole-process RSS. The VDJAM matrix has nonnegative bounded substitution penalties; ordinary
seqtree BLOSUM Gram penalties are a different metric.

Exhaustive VDJAM geometry nearest reference
-------------------------------------------

``evidence --targets-from-sample --unbounded-nearest`` reports the
minimum native VDJAM geometry distance over every usable, nonexcluded reference in each
query's declared compatible pMHC union. A minimum may exceed ``--radius``;
``n_neighbours`` continues to count only references within that radius. With
``--exclude-exact``, exclusion compares the complete junction. In paired mode,
only equality of both complete junctions excludes a reference pair, and distance
is the alpha-plus-beta sum to the same linked reference pair.

The command emits one candidate per available query/declared target when any
nonexcluded reference remains. An exact-only excluded pool produces no candidate
and keeps ``no_neighbours`` disposition. Unknown genes, invalid junctions,
unselected species and missing partners retain their query rows and existing
statuses. Without this flag, the original radius-ball candidate output is
unchanged. The new flag requires ``--targets-from-sample``.

For nearest-reference ranking with resolved V alleles, use
``evidence --targets-from-sample --resolved-v-nearest``. This selects an
unbounded minimum with the full alphabet, VDJAM, three N-terminal
and two C-terminal residues trimmed, and unit weight for the three aligned V
loops. Query and reference junctions must be canonical and at least five
residues long. Unresolved V alleles are unavailable. The bundled allele
resolver accepts model-supported aliases and interprets a missing allele suffix
as ``*01``, so equivalence on another database depends on its allele mapping.
Add ``--exclude-exact`` to reproduce the benchmark hit-list filter. Rank by
ascending ``distance`` or equivalently by descending negative distance.

This mode reduces each existing bounded native distance-matrix batch to query
minima and radius counts; it does not materialize all query/reference hit pairs.
The manifest records the selection mode and all CLI parameters. The resulting
nearest distances are uncalibrated distances, suitable for separately defined
comparator ranking; the command does not assign a specificity probability.

For full BLOSUM62 with twice the aligned CDR1 and CDR2 costs, use::

   vdjmatch evidence queries.airr.tsv --vdjdb vdjdb.zip --locus paired \
     --targets-from-sample --resolved-v-nearest --distance-matrix blosum62 \
     --v-regions double-cdr12 --exclude-exact --output-prefix paired-nearest

Each chain contributes three times the trimmed junction distance, twice the
aligned CDR1 and CDR2 distances, and one aligned CDR2.5 distance. The linked
score minimizes the sum across both chains of the same reference pair. For
single chains, select ``--locus TRA`` or ``TRB``. The benchmark option
``--exclude-exact`` removes identical full junctions from the hit list. The
ordinary annotation default retains them. To reproduce a benchmark using the
entire valid reference release, add ``--reference-population all-valid``.
The Python functions ``vdjmatch.match.geometry.distance_matrix`` and
``paired_distance_matrix`` accept ``matrix="blosum62", v_regions="double-cdr12"``;
``allow_short=True`` enables the same five-residue minimum on resolved inputs.

For commands with an explicit thread budget, the CLI caps the Polars thread pool
at that budget and honors a smaller parent ``POLARS_MAX_THREADS`` allocation.
The native sequence engine still receives the requested ``--threads`` value.
Malformed parent thread allocations fail before loading inputs.

vdjmatch apply-call-calibration
-------------------------------

The `mouse TRA operating-point recommendation <https://huggingface.co/datasets/isalgo/airr_benchmark/blob/72fb387cf6098f4135732c4e7693ea951698cb2a/vdjmatch/releases/1.0.0/calibration/README.md>`_
uses ``kernel_score >= 0.17`` for the recorded historical all-valid,
exact-retained stem4 event. It calibrates a nominal 1% null-query any-call rate;
this is not a per-panel release gate or false discovery rate among called receptors.
The four same-source observed subsamples contribute 189 calls among 19,045
panel-query observations (0.9924%); they are calibration inputs. The separate
generated panel has 872 calls among 100,000 queries (0.8720%). Correct accepted
reference calls remain 6 among 6,791 queries, unchanged from the previous cutoff.
Complete per-panel counts and the recall limitation accompany the recipe.
Application requires its matching score-producer manifest; this cutoff does not
transfer to curated references or another database build.

Apply a previously computed cutoff to independent query-level scores:

.. code-block:: bash

   vdjmatch apply-call-calibration queries.tsv --calibration calibration.calibration.json --output calls.tsv

The input has one unique ``query_id`` and the recipe's numeric score column per query. The command
does not read query outcome labels or fit a threshold. It preserves all input
columns and adds ``call_status`` (``accepted`` or ``no_supported_match``) and
``call_score`` (null for rejected queries). A missing score is rejected; a tie at
the frozen cutoff is accepted. An ``abstain_all`` calibration rejects every query.
The manifest records both input hashes and exact accepted/rejected/no-score counts.
Input label columns, if present, remain metadata or candidate evidence; they are
not accepted predictions when ``call_status`` is ``no_supported_match``.

Add ``--null-cases calibration-input.tsv`` to report per-query ``p_null`` and
``E_null`` from the frozen null scores. Supply the original input to
``calibrate-calls`` or ``calibrate-ordered-calls`` so its SHA-256 matches the recipe. Only rows
with ``outcome=null`` define tails. For each source, let N be all null queries
(including no-hits), and k the number whose selected scores are at least as
extreme as the query score (including ties). Then P=(k+1)/(N+1) and E=k/N.
The output uses the largest value across sources and exports every source's k,
N, P and E to ``calls.tsv.null-tails.tsv``. An unsupported query has P=1 and E=0.
Input scores and the frozen cutoff decision remain unchanged.

``calibrate-calls --score-column likelihood_score`` freezes that column in the
recipe. Application and null tails then require the same column, retaining any
historical ``score`` column as evidence. The default remains ``score``.

P is a conservative rank P-value under exchangeability of query and null scores
from the same complete selection pipeline. E is the observed expected false
calls per query at that fixed score threshold; it is not a confidence bound.
These tails do not establish biological binding probability or independence of
peptide-withheld observations. Query outcome labels do not enter this calculation.

Use a calibration produced by the same entire scorer, reference, geometry and
winning-label selection pipeline. A recipe containing ``pipeline_binding``
requires ``--input-manifest producer.manifest.json``. The command validates its
single-chain species, reference population/hash, exact-hit policy, geometry,
selection and model/software identities before writing outputs. Different or
missing identities fail explicitly. Generic unbound empirical recipes remain
supported; their caller owns pipeline compatibility. Application supplies the
rejection step and preserves the annotation API's existing decisions. Matched
open-set calibration still requires fresh null scores from that exact pipeline.
Retained exact-reference evidence is not proof of
biological binding. Rejection means insufficient support for a VDJdb assignment,
not proof that a receptor cannot bind anything.

Open-set performance depends on repertoire composition. For illustration, among
10,000 queries with 99% unknown specificity, 1% false calls among the 9,900 unknown
queries give 99 false calls. Even perfect recall of the 100 covered queries then
gives only 100/199 accepted-call precision. The empirical null-call rate and the
biological binder probability are different quantities.

vdjmatch calibrate-calls
------------------------

Reduce final query-level decisions into tie-aware empirical operating points:

.. code-block:: bash

   vdjmatch calibrate-calls cases.tsv --target-fpr 0.01 --output-prefix calibration

Add ``--input-manifest producer.manifest.json`` to freeze the complete supported
single-chain kernel pipeline identity in the recipe. Apply that recipe with
``apply-call-calibration --input-manifest query-producer.manifest.json``; the
producer formats may differ, but their canonical scoring identities must match.
This keeps exact-retained ordinary calibration separate from exact-excluded
benchmark calibration. Paired and mixed-population bindings require a separate
declared decision and null contract.

The flat input has one unique ``query_id`` per query, a numeric ``score``, an
``outcome`` (``correct``, ``incorrect`` or ``null``), and ``null_source`` for
null queries. Correct/incorrect describe the winning label on labelled VDJdb
queries. Resolve candidate competition and ambiguity before making this input;
per-candidate rows would estimate a different error rate. Use null scores for
abstention, retaining those queries in denominators. Invalid queries must have
an explicit disposition in the upstream source record.

Higher scores are stronger by default; ``--lower-is-better`` supports distances
or P-values. Ties are indivisible. The command selects the most permissive
cutoff for which each null source independently meets the requested empirical
any-call rate. If none is usable, it reports ``abstain_all`` with a null cutoff.
It writes ``.operating_points.tsv`` and ``.calibration.json`` with separate
null counts/rates, labelled-query correct-call recall and call precision.
Generated nulls do not enter the labelled-query precision denominator.
Labelled queries are optional. A null-only input selects from the observed
null scores and leaves recall and precision unavailable. Including labelled
queries adds their scores to the candidate cutoff grid. It can change the
numeric cutoff while preserving the selected null calls.

This command computes an empirical recommendation candidate. The input hash
is recorded; callers must also pin the producing scorer, geometry, reference,
model/seed, identity exclusion and query populations before recommending it.
Calibration data must match the actual winning-label sample annotation path.
A target of 1% measured null calls describes the declared null population.
For ordinary VDJmatch annotation, use the matched null bank in :ref:`cli-annotate`.

Recommended P-value/probability cutoffs are optional sample-query guidance.
Principal benchmark evaluations use all eligible values: ROC/AP use continuous
scores, and accuracy/F1/confusion state their decision rule. Optional metrics at
a recommendation cutoff remain separate and retain below-threshold/no-hit rows.
The command does not change annotation defaults or enforce cutoffs on benchmarks.

Single-chain ``match --exclude-exact`` filters exact target/control hits while
retaining the full target and control population sizes in the evidence reducer.
The historical ``fixed_ball_punctured`` output label is retained for compatibility;
it denotes hit filtering, not removal from the model.

Exact-self exclusion is a benchmark option. Ordinary sample annotation retains
exact VDJdb hits; recommendations for nonexact extrapolated matches should not
screen out that direct evidence. Exact sequence identity is certain. A shared
single-chain sequence with multiple specificity labels still requires an
ambiguous disposition rather than a unique antigen call from identity alone.

vdjmatch calibrate-ordered-calls
--------------------------------

Fit a cutoff for a predeclared population any-call cap from one IID null
sample. Supply one row per query, all with ``outcome=null`` and the same
nonempty ``null_source``. The input score represents the final decision
after label selection. Use a null score for an abstention or unsupported
query, and keep those rows in the sample.

.. code-block:: bash

   vdjmatch calibrate-ordered-calls nulls.tsv --target-fpr 0.01 --confidence 0.95 --output calibration.json
   vdjmatch apply-call-calibration queries.tsv --calibration calibration.json --output calls.tsv

For 100,000 null queries this selects order-statistic allowance 948. The
recipe records the strict score boundary and an equivalent inclusive
cutoff at the adjacent binary64 value. Every tie at the boundary is
rejected. An ``abstain_all`` recipe rejects every query if no allowance
qualifies or no representable score clears the boundary. The recipe
records the binomial bound separately from the observed call rate.
It also records ``empirical_E_cutoff``, the allowance divided by the
null sample size. When this cutoff exists, ``--null-cases`` reports
``E_null`` and the accepted rows are exactly the supported queries
whose ``E_null`` is at or below the cutoff.
By default, higher scores pass. An unbound recipe can
instead use ``--lower-is-better``. Use ``--input-manifest`` for supported
producer binding. See :doc:`score-formalism` for the order-statistic argument.
The guarantee requires independent draws from the declared null
population and the complete scorer, reference and decision rule frozen
before examining the null. Keep the recipe for these assumptions and
the bound, which the generic apply command does not evaluate.

vdjmatch reference-calls
------------------------

This benchmark command queries distinct full-junction/V/J keys from peptides with
at least 30 valid records for the selected species and chain (before self-exclusion), retains every query disposition, and excludes full-junction self hits.
Ordinary ``match`` continues to retain exact hits. ``--leave-epitope-out`` instead
queries each distinct key/truth-peptide appearance and removes that entire peptide
across all MHC restrictions before candidate reduction. One native query batch
covers all eligible folds; the result agrees with physically removing each peptide.
The searchable reference remains complete, as in ordinary sample annotation.
``--min-target-records`` changes benchmark target eligibility only; target support
and retained/excluded record counts are exported.

.. code-block:: bash

   vdjmatch reference-calls --vdjdb reference.zip --locus TRB \
     --threads 12 --output-prefix labelled
   vdjmatch reference-calls --vdjdb reference.zip --locus TRB \
     --leave-epitope-out --threads 12 --output-prefix withheld

The default ``--scorer original`` retains the existing scoring and curated
reference-valid policy. ``--reference-population all-valid`` explicitly includes
all canonical valid junctions, including source records excluded by benchmark
curation; ``curated-benchmark`` remains this command's default.

``--scorer stem4`` exports the final selected ``kernel_score`` for single-chain
calibration. It uses raw BLOSUM62 costs, trim3, depth 4 stem geometry, radius 585,
the recorded 153-cutoff ladder and V-bounded evidence. Each peptide first takes
its maximum over MHC restrictions, then all peptides compete; ties retain an
explicit ambiguous disposition. The entire selected-policy reference includes
sparse peptides. Peptide-withheld folds remove full peptide memberships before
counts, population sizes and shared-key exclusivity, in one native batch.
Distinct anchored-AA-junction/V/J identities are retained, with truth peptide
also part of withheld query identity. Exact exclusion removes the full junction
across V/J identities. Invalid genes and no-support queries remain in outputs.

``--exact-policy exclude`` is the benchmark default. For a separately calibrated
ordinary annotation pipeline, ``--exact-policy retain`` keeps exact evidence
while preserving peptide withholding and all query identities. The manifest
records the policy; a cutoff from excluded queries cannot be applied to retained
queries. This option produces calibration inputs and does not supply a cutoff.

.. code-block:: bash

   vdjmatch reference-calls --vdjdb reference.zip --locus TRA --scorer stem4 \
     --reference-population all-valid --leave-epitope-out --threads 12 \
     --output-prefix stem4-withheld

Stem4 uses the other-peptide reference background. Explicit ``--control`` and
nondefault ``--scope`` are rejected; ``human``/``mouse`` species aliases are accepted.
Only ``--calibration-score score`` is compatible; component E/P values cannot
calibrate this final scalar. Its outputs are calls, calibration cases, truth,
source-record target support and a geometry/model/source-hashed manifest.
Calibration must bind this scorer, selection and reference policy.
Unresolved V calls use the same fixed co-locus template as ``evidence``;
calls retain original V identities and geometry-imputation flags.

Paired reference nulls require both ``--locus paired`` and
``--leave-epitope-out`` with ``--scorer stem4``. Queries retain genuine TRA/TRB
linkage, both V/J identities and their source complex IDs in the truth table.
Eligibility requires at least 30 source records for either chain and peptide
before exclusion; paired or unique-key counts do not replace source counts.
The truth peptide is removed from all linked and marginal hit populations,
counts, sizes and shared-label memberships. Unlinked compatible chain references
remain available to the two marginal axes.

.. code-block:: bash

   vdjmatch reference-calls --vdjdb reference.zip --locus paired --scorer stem4 \
     --leave-epitope-out --reference-population all-valid --exact-policy retain \
     --threads 12 --output-prefix paired-withheld

The paired statistic is ``kernel_any_axis_score``, the maximum of the final
selected linked, alpha and beta scores. This defines an any-axis call event and
introduces no combined label. Paired ``vdjmatch evidence`` outputs preserve the linked
``kernel_score`` and existing labels, and add ``kernel_alpha_score``,
``kernel_beta_score`` and ``kernel_any_axis_score`` with marginal ties.
Fit/apply a matching recipe with ``--score-column kernel_any_axis_score``, or
use a flat ``score`` column projected from that statistic with its matching
``--input-manifest``. A paired recipe rejects the linked ``kernel_score``.
Reference population, exact policy, geometry, sources and model must match;
the command provides null inputs and does not supply a precomputed cutoff.

``paired-score`` exports a separate continuous linked-first candidate from a
native paired selection, with no new search or fit:

.. code-block:: bash

   vdjmatch paired-score native.selection.tsv --input-manifest native.manifest.json \
     --output-prefix linked-first

Positive linked evidence supplies ``score``; otherwise the existing any-axis
score retains marginal support. No supported axis gives an explicit no-score
row. All original identities, component values and metadata remain unchanged.
The reducer validates the native any-axis maximum and the query-pair count
when declared in the manifest. It records input/output hashes.
Its ``.scores.tsv`` is continuous ranking evidence, unlike the decision
indicators from ``paired-labels``. It changes no default or label assignment;
the existing any-axis call calibration does not apply to this candidate.

For experimental winner-conditional filtering, supply ``--withheld-manifest`` with
the paired ``reference-calls --leave-epitope-out`` manifest and its sibling
``.calls.tsv``. The reference, geometry and exact-hit policy must match the
annotated population. Let *n* count withheld reference queries with a unique
supported winner for the same peptide and axis. Let *k* count their scores at
least as large as the observed one. The output reports ``null_queries``,
``E_null = k/n``, and the inclusive rank ``p_null = (k+1)/(n+1)``.
A unique supported winner passes at ``p_null <= 0.01``. Missing groups and
ambiguous winners abstain with empty null depth and tail fields. This tail
conditions on the winning peptide and axis. The database-wide any-axis event
has its own calibration, and full HLA restriction requires evidence from the
winning reference records.

The original scorer requires a matching raw ``--control`` repertoire for nonbundled
species/loci. Its output
includes continuous candidates, calls, full truth labels, calibration input and a
manifest. Wrong labels and no-hit/ambiguous dispositions remain in denominators.
Calibration input uses the existing winning-label ranking ``score`` by default.
``--calibration-score E`` exports the expected number of background hits in the
candidate reference population; ``--calibration-score p_enrichment`` retains
the enrichment-tail diagnostic. Neither diagnostic measures winning-label error.
The enrichment P-value depends on the observed
number of neighbours and is not the probability of a false winning-label call;
it is not interchangeable with an E-value or a biological posterior.
``--calibration-score score`` exports the existing winning-label ranking score.
``calibrate-calls`` reports its empirical expected false calls per query as the
largest observed null-source any-call tail at each cutoff. For an all-null batch
of Q comparable queries at a common cutoff, Q times that rate gives the
worst-source estimate among the represented populations. The per-source rates
give a composition-specific estimate when the null population counts are known.
Summing expectations requires no independence assumption. Transport to a new
population requires validation. The any-call rate and Poisson neighbour-count
E-value count different events.
Neither this command nor ``calibrate-calls`` supplies a biological posterior or
filters principal accuracy/ranking evaluations with a recommended cutoff.

Fixed V/J versus NDN geometry
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The experimental ``evidence --position-weighting ndn`` arm requires
``vdjmatch[ndn]`` and a seqtree native build with per-input positional weights.
Use it with ``--background`` and default ``--junction-ends trim32``. It weights
verified ARDA V/J junction flanks by0.1 and NDN by1, retaining the VDJAM
substitution matrix, V-loop contribution and positive length-gap costs.
Aligned substitutions use the larger of the query and reference position weights.

Annotation uses one shared query/reference/control catalog. Conflicting or
ambiguous J calls, missing calls, changed junctions or unusable boundaries retain
uniform full weight. No benchmark sequence is repaired. The CLI emits
``.boundaries.tsv`` with every eligible junction/V key and its disposition; the
manifest records geometry, counts and source identities. Generated draw
multiplicity and observed junction/V population units remain unchanged.

This option changes background enrichment/local-rank geometry only. The nearest
distance output retains its VDJAM geometry. It provides an
experimental ranking contrast, with no default annotation or confidence change.

Fixed V-loop information contrast
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

``evidence --v-loop-weight 0`` is an experimental CDR3-only
contrast against the default ``--v-loop-weight 1``. Both retain identical
query/reference/control V-call eligibility, full identity keys and optional
exact puncturing. Only CDR1/CDR2/CDR2.5 distance offsets are removed;
CDR3 substitution, gap, trim and positional geometry remain the same.
The option applies to nearest distances and background count/mass/rank
batches, including linked alpha/beta pairs against the same reference pair.
No arbitrary fitted weight or task-specific blend is exposed.

This contrast isolates V-loop information within the eligible population;
it does not establish a recall-preserving CDR3 shortlist, recover queries
with missing V calls, or transfer calibrated recommendations between
geometries. The manifest records the experimental geometry and weight.
Native rival manuscript parameters remain unchanged.

Reference-selected distance radii
---------------------------------

``reference-radius`` derives a distance radius from nonexact nearest neighbours
within each reference full-pMHC group::

   vdjmatch reference-radius --vdjdb REFERENCE --locus paired --threads 4 \
      --output-prefix reference-radii

The strongest confirmed normalized Kneedle bend wins. Outputs ``.radii.tsv``,
``.nearest.tsv`` and a provenance manifest. Distinct full
junction/resolved-V keys define the search population; paired mode uses genuine
linked receptors and the summed distance to the same reference pair. Source
observation counts and unavailable keys remain explicit.
Unresolved V calls receive the fixed co-locus template used by ``evidence``.
The nearest-distance table retains ``original_v0`` (and ``original_v1`` for
pairs) and geometry-imputation flags; imputation does not merge original keys.

The matrix supplies junction and V-loop costs, gaps,
coverage units and the knee-radius ratio. The manifest records this geometry;
radii from different matrices are not interchangeable. ``pam250``, ``mj`` and
``vdjam`` are also supported by the existing distance backend.

``evidence --reference-radius`` applies this selection to each
compatible reference union in the chosen target set. It requires uniform geometry,
V loops, ``--nearest-rank --unbounded-nearest``,
``--neighbour-weighting local-rank --background vdjdb-other``, and
either ``--targets-from-sample`` or ``--all-targets``. Its additional
``.radii.tsv`` records the raw knee, selected integer radius and disposition;
``selected_radius`` accompanies each enrichment row. The exhaustive nearest
search remains uncensored.

Both commands use ``--knee-floor-factor 0.5`` times the median positive knee
within the same species, locus and geometry. If there are no positive knees,
the floor uses the median positive nonexact nearest distance. Missing knees
remain missing in ``reference-radius``; the scoring command explicitly falls
back to its positive fixed radius. The default fallback is 22.5 times
the largest substitution cost, which is 42412.5 for VDJAM.
No positive scale means no inferred radius.
The scoring command rounds either selection upward to a multiple of
the matrix distance quantum, which can admit an additional boundary.
These are experimental ranking radii, without transferred probability calibration.

Cohort-relative paired evidence ordering
----------------------------------------

The opt-in ``paired-evidence-order`` command reduces existing fixed-radius
VDJAM geometry evidence; it performs no sequence search and changes no default scorer::

   vdjmatch paired-evidence-order evidence.tsv --output ordered.tsv

Supply one row per linked query, cohort, species and full pMHC. Required columns:

* ``query_id``, ``cohort``, ``species``, ``epitope``, ``mhc_a``, ``mhc_b``,
  ``mhc_class`` identify the observation and ranking population. Unspecified MHC fields may be null; query, cohort, species and epitope must
  be non-null and nonempty. Duplicate identities within a population are rejected.
* ``paired_score`` is the fixed-radius paired rank Bayes-factor statistic at
  distance 90; ``fallback_score`` is the original paired score.
  ``alpha_score`` and ``beta_score`` are the original single-chain scores.
  Higher values mean stronger evidence. These fields must be finite numbers or
  null; null scores tie below finite values. Convert unavailable infinite scores
  to null before invoking the command.
* ``n_reference_pair``, ``n_reference_alpha``, ``n_reference_beta`` are
  nonnegative UInt32 integer neighbour counts from the same fixed-radius geometry.
  Pair support counts common linked reference pairs, not independent chain hits.
  Null counts mean unavailable support and are treated as zero for routing.
* ``paired_available`` is a non-null Boolean indicating that both query chains
  are present and valid. A missing chain makes it false; an observed chain with
  no reference hits remains available even if its score is null.

Block 1 requires common-pair support and orders by ``paired_score``. Block 2
requires no common-pair support and at least one supported chain; it sums the
average ranks of alpha and beta scores computed separately within block 2.
Block 3 orders the remaining queries by ``fallback_score``. Unavailable pairs
always enter block 3. Equal statistics and equal rank sums remain tied.

Input fields and row order are preserved, with counts normalized to nullable
UInt32. Output adds ``evidence_block``
(UInt8, 1/2/3), ``evidence_status`` (``common_reference_pair``,
``single_chain_only``, ``no_reference_neighbour`` or
``paired_evidence_unavailable``), ``within_block_rank`` and ``evidence_score``.
Within each cohort/species/full-pMHC block, average ranks run from 1 to the
block size n. The score is ``(3 - evidence_block) + within_block_rank / (n + 1)``;
higher is better, and blocks have strictly disjoint score ranges.

Provide the complete cohort in one invocation: changing its membership can
change ranks and the block-2 order. Scores are not comparable across batches or
pMHC populations. Labels are never consumed, and no P-value, E-value, posterior
or biological specificity probability transfers to this empirical ordering.

Curated independent source support
----------------------------------

``reference-support`` exports distinct nonempty source-reference counts for exact
full junction/V/J, locus, species and full pMHC. Curated excluded records never
count. Repeated observations from one source count once. Distinct reference IDs
do not establish independent experimental validation or guaranteed binding.

.. code-block:: bash

   vdjmatch reference-support --vdjdb REFERENCE --min-refs 2 --output support.tsv

``--gene-level`` explicitly strips V/J allele suffixes for gene-resolution
comparisons. The default retains source allele identities. Missing receptor
fields do not establish replicated support. The output JSON records reference
identity, source/valid record counts, retained keys, table hash and elapsed time.
This is an evaluation subset tool; it never filters the searchable reference.





vdjmatch reference-structure
----------------------------

Inspect the reference composition that can guide chainwise scoring weights:

.. code-block:: sh

   vdjmatch reference-structure --vdjdb reference.zip --species human --locus TRB \
     --epitope NLVPMVATV --threads 4 --output-prefix structure

The command writes ``structure.structures.tsv`` with one row per full peptide–MHC
population, ``structure.degrees.tsv`` with its degree histogram, and
``structure.lengths.tsv`` with coverage at each exact junction length, and
``structure.genes.tsv`` with V/J usage overall and by exact length.
``--targets-from-sample AIRR_TABLE`` uses the compatible restriction unions declared
by that table. ``--reference-population`` selects ``curated-benchmark`` (default)
or ``all-valid``.

Add ``--control RAW_REPERTOIRE`` to compare V/J composition against the supplied
rearrangement control. The existing control reader and event normalizer preserve
joint junction/V/J recombination-event weights and report excluded raw rows.
Read abundance does not define event counts. The additional
``structure.control-genes.tsv`` reports event counts and unique junction/gene-key
counts, overall and within each exact junction length, with alleles pooled.
``structure.genes.tsv`` retains every reference row and denominator, and adds
the matching control counts/fractions and two descriptive ratios:
``record_to_control_event_ratio`` divides the reference record fraction by the
control event fraction; ``key_to_control_event_ratio`` uses the reference
junction/gene-key fraction as numerator. The sampling units remain explicit.
Unresolved reference genes, genes not observed in the control, and absent control
lengths have separate status values. Ratios with zero or unavailable control
frequency are null; no pseudocount or cross-length fallback is applied.
These ratios describe composition relative to the supplied control and do not
establish antigen selection, structural contacts, binding confidence or a scorer
assignment. The manifest records the raw-control identity, retained/excluded rows,
event counts and normalizer source identity.

The same control enables ``structure.spectratype.tsv`` and the exact histogram
``structure.spectratype-lengths.tsv``. These use distinct full-junction/allele-pooled
V-gene/J-gene keys with equal weights in both populations, retaining unresolved
genes as explicit null categories. Their empirical CDF maximum distance is a KS
effect size without a p-value; Wasserstein-1 distance is measured in residues.
Signed mean and ordinary sample-median shifts subtract the control value from
the reference value. The control's inclusive central interval uses inverse-CDF
2.5% and 97.5% endpoints (smallest observed length whose cumulative fraction
reaches the probability). Reference tail mass counts only lengths strictly
outside those endpoints. Discrete length gaps and void bins need no smoothing,
or Gaussian assumption. ``length_kl_bits`` is KL(reference || control) in
bits per key, infinite if any reference length lacks control support.
``length_js_bits`` is equal-mixture Jensen–Shannon divergence, between zero
and one bit, including disjoint supports. These describe length selection;
neither field alone establishes above-noise class support.

``structure.degrees.tsv`` also exports ``inclusive_degree=degree+1``: self
counts once, so orphans have inclusive degree one. The accompanying
``structure.clonotype-degrees.tsv`` retains distinct junction/V-gene/J-gene
keys with unambiguous alleles pooled. Unresolved V/J categories stay in the
denominator and their counts are reported. Different genes sharing an exact
junction remain separate vertices. The legacy ``.degrees.tsv`` and
``hamming_*`` summaries retain unique-junction vertices.
``structure.graph-acquisition.tsv`` gives exact expected edge counts and
connected/orphan sampled clonotypes under uniform sampling without replacement
from this observed Hamming<=1 graph. It uses up to 25 geometric depths through
the full distinct-clonotype count. This is interpolation of observed graph
structure, without extrapolation to unseen families. It does not treat
overlapping neighbourhoods as disjoint taxa for Chao coverage.

The structure summary additionally reports similarity-aware ``graph_hill0``,
``graph_hill1`` and ``graph_hill2``. With uniform mass over N gene-level clonotypes and
binary self-inclusive Hamming similarity, ordinariness is ``z=(degree+1)/N``.
The three summaries are ``mean(1/z)``, ``exp(-mean(log(z)))`` and
``1/mean(z)``. Shannon-equivalent entropy uses natural logs; ``N/Hill`` is
reported as enrichment. An orphan graph has Hill=N/enrichment=1; a complete
graph has Hill=1/enrichment=N. No additional search or dense matrix is needed.
Separate ``degree_chao1`` and ``degree_chao_coverage`` apply existing vdjtools
estimators to the synthetic count vector ``degree+1``. Their exported
``degree_mass`` is the sum of these counts; degree singletons are orphans
and degree doubletons have one neighbour. ``degree_chao_status`` labels this
degree-mass proxy. Ordinary occurrence-based Chao coverage remains available
through ``reference-coverage``.

Add ``--publicity`` with ``--control`` to measure epitope record publicity by
one additional native seqtree batch. Full-junction Hamming distance at most
one includes exact matches and excludes indels. Control junctions are unique;
reference source-record multiplicity is retained. ``publicity_record_fraction``
is the fraction of valid reference records with at least one control match.
``publicity_mean_control_fraction`` divides the matching record/control-junction
pair count by valid reference records times distinct control junctions.
Both integer numerators and denominators are exported. These pooled-control
statistics do not estimate donor prevalence or determine germline origin.

Use ``--neighbor-draws 200`` for same-N background comparisons. N counts
distinct allele-pooled full-junction/V-gene/J-gene clonotypes. Uniform draws
without replacement use all valid same-species/locus VDJdb clonotypes and,
with ``--control``, observed control clonotypes, ignoring event/read abundance.
Each independent replicate supplies nested prefixes for every requested N;
draws across N are correlated. One native Hamming batch searches the union of
sampled junctions per background. Different clonotypes sharing an exact
junction remain neighbours; self is excluded.
``structure.neighbor-draws.tsv`` retains every replicate. The separate
``structure.neighbor-background.tsv`` gives observed values, draw means,
medians and 10th/90th percentiles for pair density, connected fraction and
mean degree, plus observed/mean ratios. Zero/zero is unavailable and a
positive value over zero is infinite. Empty or undersized backgrounds remain
explicit. These are random-background distributions, not bootstrap confidence
intervals or a knee-selection procedure. No Pgen matching is applied here.

The control also enables ``structure.motifs.tsv``. Select its projection with
``--motif-mode exact3`` (full-amino-acid 3-mers), ``wild4`` (full-amino-acid
4-mers with one wildcard at each of the four positions), ``imgt3`` (3-mers
in the eleven IMGT classes), or ``imgt_wild4`` (the existing default).
Each row labels ``motif_mode`` and ``motif_alphabet``; the manifest records
window size and mask positions. All views use full anchor-inclusive junctions
and once-per-junction/V-gene presence, with the same V/length denominators and
missing-control statuses. Their information values describe separate, dependent
projections and must not be added together. The bounded counter reuses the
existing tokenizer and rejects a count buffer above 256 MiB before allocation.
The separate ``idf`` and ``tfidf`` fields use control junction/V keys as
documents: ``idf=1+ln((M+1)/(df+1))`` and ``tfidf=(n/N)*idf``. Here ``M``
is the number of distinct control junction/V keys, ``df`` their global motif
document frequency, ``N`` the target's total junction/V-key count and ``n``
the keys containing the motif in the row's V/length stratum. Repeated windows
count once per document. No vector norm is applied. The same global IDF is
used for both length scopes; TF-IDF and binary selection bits remain separate.

Use ``--motif-mode full20`` for just full20 3-mers and single-X 4-mers at all
four mask positions. Add ``--epitope-idf`` to keep a second IDF based on the
complete same-species/locus reference, independent of ``--epitope`` filters.
Its documents are epitopes with at least ``--min-records`` valid source records.
Within each V/length stratum, ``epitope_documents`` counts eligible epitopes
and ``epitope_document_frequency`` counts those containing the motif at least
once. ``epitope_idf=1+ln((epitope_documents+1)/(epitope_document_frequency+1))``;
``conditional_epitope_tfidf=reference_fraction*epitope_idf`` uses conditional
motif presence. ``control_idf`` preserves the original control IDF, while
``conditional_control_idf_bits=log2(control_keys/control_with_motif)`` measures
conditional control rarity (infinite if absent; null if no control stratum).
These are distinct descriptive axes. Control commonness alone does not prove
germline origin, and epitope IDF alone does not establish held-out accuracy.

Add ``--mock-replicates 200 --seed 0`` to export ``control_tfidf_mean``,
``control_tfidf_lo`` and ``control_tfidf_hi`` in the same motif table. These
are the mean and 2.5/97.5 percentiles from the existing Pgen-matched control
sampler, with IDF fixed. Source-record counts are matched within one-bit Pgen
strata before both real and mock populations collapse to junction/V keys.
Joint junction/V/J event slots are sampled without replacement; V/J and length
are not matching constraints. An absent mock token/stratum contributes zero.
These are matched-control envelopes, not confidence intervals for selection
bits or final specificity probabilities. Replicates default to zero (off),
and otherwise must be at least two. Without a supplied feature file, one
fresh native vdjtools batch computes inclusive Hamming-1 junction probability
mass for the reference/control union. Per-target seeds are stable under target
ordering.

``reference-structure``, ``reference-coverage`` and ``reference-diagnostics``
also accept ``--pgen-features PREFIX.features.parquet`` with ``--control`` and
``--mock-replicates``. This explicitly reuses the requested durable Hamming-1
Pgen features written by ``pgen --control CONTROL --mismatches 1``. The companion
``PREFIX.manifest.json`` travels with the table; its filename and SHA256 bind
the feature data. It must identify species/locus, ``mismatches=1`` and
uncollapsed model files. The consumer verifies the complete consumed model-file
set against its bundled model and requires sorted unique canonical junctions,
finite probabilities in [0,1], and coverage of every valid reference/control
junction. It performs no Pgen recomputation when features are supplied. The
matching bins then use closed Hamming-1 probability mass. Reference bins absent from the controls,
including zero mass, share the lowest occupied control bin with enough event
slots for all mapped source rows plus its existing occupants;
the stored probabilities remain unchanged. The default fresh
route retains exact-junction mass. Diagnostic manifests record the feature and
producer-manifest hashes and model identity. These are reusable model features;
control draws and diagnostic calculations remain fresh within each invocation.

Compute fixed control reductions once with ``prepare-control --control RAW
--species human --locus TRB --threads 12 --output-dir NEW_DIRECTORY``. It stores
the normalized event table, gene counts and four motif-count models with raw-input
and file hashes. Supply ``--control-model NEW_DIRECTORY`` alongside the original
``--control RAW`` in later structure, coverage or combined diagnostics to reuse
these explicit prepared inputs. The consumer validates their population and
hashes; matched draws, reference features, graphs and bootstrap outputs are fresh.

With the same ``--control`` option, ``structure.genes.tsv`` also reports
``gene_bits``, ``length_bits`` and ``joint_bits``. These use distinct
junction/gene keys on **both** sides, rather than the event fractions used by
the two ratios above. Positive pointwise bits indicate enrichment and negative
bits indicate depletion. The companion ``structure.information.tsv`` contains
one row per full-pMHC/species/locus/segment and length scope:

.. list-table:: Information fields (bits per junction/gene key)
   :header-rows: 1

   * - Field
     - ``all_lengths``
     - ``exact_length``
   * - ``length_information_bits``
     - Zero
     - :math:`D_{\rm KL}(P_e(L)\Vert P_0(L))`
   * - ``gene_information_bits``
     - :math:`D_{\rm KL}(P_e(G)\Vert P_0(G))`
     - :math:`\mathbb E_{P_e(L)}D_{\rm KL}(P_e(G\mid L)\Vert P_0(G\mid L))`
   * - ``joint_information_bits``
     - Marginal gene information
     - Sum of length and conditional gene information

Here :math:`G` is V or J, :math:`L` is anchor-inclusive junction length,
:math:`P_e` is the target distribution and :math:`P_0` the empirical control.
V and J are separate projections. Counts include all original mass. Missing/nonfinite pointwise gene or length
contributions receive neutral zero-bit imputation, retaining per-row
``gene_bits_imputed``/``length_bits_imputed`` flags and original
``unresolved_comparison_keys``/``unavailable_length_keys`` counts. The summary
status is ``available_neutral_imputation`` when needed; other contributions
remain usable. The displayed KL identities apply to fully observed estimates;
imputed summaries are neutral-filled descriptive contributions. Missing MHC fields remain explicit
context values. Reference/key/control counts and the sampling units are retained.
These descriptive information estimates do not select a score or supply a
P-value. See :doc:`selection-information` for the likelihood and chain-rule
interpretation, and :doc:`control-calibration` for final-score tails.

The same control-aware run writes ``structure.motifs.tsv`` with reduced
single-wildcard four-mer presence within V genes, both pooled over lengths and
at each exact junction length. Each row retains motif-present counts and full
key denominators on both sides, ``presence_bits`` and the binary
``motif_information_bits``. The fixed eleven-class alphabet, all four masks and
full-junction windows match the motif diagnostic of :doc:`selection-information`.
Repeated windows count once per
key; V alleles and alternative J annotations do not multiply a key. Only
reference-observed tokens are listed. Empty control strata and unobserved motif
presence/absence are explicit unavailable states; no infinite evidence or
pseudocount replaces them. The manifest counts short reference keys without a
four-residue window. J usage and motif position are not conditioned here.
The tokenizer runs in bounded blocks, and each target table is written directly
to the final output. Overlapping motif information is not added as independent
evidence or used to change the current scorer. See :doc:`selection-information`
for the Bernoulli likelihood-ratio interpretation.

The germline outputs ``structure.germline-map.tsv``, ``structure.germline.tsv``
and ``structure.germline-information.tsv`` project those V-key counts onto
individual CDR1/CDR2/CDR2.5 alignment columns, with full residues and eleven-class
alphabets kept separate. All bundled alleles must agree before a residue is
confirmed; missing or allele-dependent states retain their mass. Positions are
one-based model alignment columns. ``consensus_bits`` and
``consensus_information_bits`` describe the gene-consensus annotation.
``residue_bits_lower`` instead allows every compatible or unresolved control gene
in the background count; it bounds empirical residue enrichment over the
allowed allele assignments. Zero compatible control counts remain unavailable.
The original junction/V-key sampling unit is preserved after projection, so
merging genes with shared residues does not deduplicate their keys. These are
separate correlated views, without an inferred allele mixture, P-value or fitted
score choice. See :doc:`selection-information` for the bound and its assumptions.

The graph has one vertex per unique anchor-inclusive junction and an edge for
one amino-acid substitution, with no indels. One native batch searches the entire
selected reference population. The complete reference graph and its composition
remain fixed for all queries; no query-specific graph is rebuilt or exported.

Outputs report exact source-record, junction, clonotype-key, component, isolated-
junction and edge counts; largest-component and clustered fractions; component
entropy; size-weighted component size; junction-length mean/SD/entropy; and V-gene
entropy/effective diversity. Entropies use natural logarithms. Lengths include the
conserved junction anchors. V usage counts unique junction/resolved-V-allele keys
with allele-stripped gene categories. Missing or unmodelled records are counted
explicitly. An empty population has unavailable composition fractions and entropies.

``structure.degrees.tsv`` reports the exact Hamming-one degree histogram as flat
``degree,junction_count`` rows for each full reference population. These nodes
include every valid full junction, even when its V gene is unresolved. The summary
table adds ``hamming_`` counts, mean/variance/maximum degree, median, 10th and 90th
percentiles, and isolated fraction for that population. Quantiles use linear
interpolation. These degree distributions describe the fixed full reference; the existing modeled connectivity columns retain their stated
V-resolution and length requirements.

``structure.lengths.tsv`` reuses those same fixed graph nodes and edges. Each row
reports one exact ``junction_length`` in amino acids, ``valid_reference_records``,
``modeled_reference_records``, unique ``junctions``, ``graph_edges``,
``isolated_junctions``, ``mean_degree`` and ``isolated_fraction``. Duplicate source
records count separately from graph nodes; valid short junctions and unresolved
V genes remain in the graph. Modeled records additionally require a resolved V
allele and junction length of at least eight. The inherited ``source_observations``
and invalid/unavailable counts describe the whole pMHC population, not the length
stratum. An empty population has one row with null length, zero counts and null
degree/fraction. Hamming edges never connect unequal lengths. Thus a rare length
can have neighbours, and a missing neighbourhood does not establish nonrecognition.

``structure.genes.tsv`` counts V and J separately among all valid reference
records, including short junctions and unresolved genes. Alleles are pooled;
ambiguous, missing or wrong-locus calls remain the null gene category with
``gene_status=unresolved``. ``length_scope`` distinguishes ``all_lengths`` from
``exact_length``; a null length denotes only the full population.
``record_fraction`` divides ``reference_records`` by ``total_reference_records``.
``key_fraction`` divides distinct ``junction_gene_keys`` by
``total_junction_gene_keys`` within each segment and length scope, including the
unresolved category. Counts are not read abundance. These compositions are not
background-adjusted germline enrichment or evidence of direct structural contacts.

These are reference morphology features. The command fits no weights, makes no
recognition claim and supplies no P-value. Its manifest records population policy,
raw reference identity, feature definitions, source hashes and output hashes.

vdjmatch graph-noise
--------------------

Rank an existing receptor graph by triangle support:

.. code-block:: sh

   vdjmatch graph-noise nodes.tsv --edges edges.tsv --output ranked.tsv

The node table needs a unique ``node_id`` for every construct, including
isolates. The edge table contains endpoint IDs in ``a`` and ``b``. Repeated or
reversed copies count as one undirected edge. Self-edges contribute zero.
The output preserves node order and columns and appends ``degree``,
``triangle_degree`` and ``noise_rank``. Triangle degree counts incident edges
whose endpoints share a third neighbor. The best rank is one. At zero triangle
degree, connected constructs rank ahead of isolates. Remaining ties share a rank.

Supply ``--retain N`` to append ``retention_weight`` for a caller-specified
node budget. Ranks above the cutoff receive weight one, ranks below receive
zero, and nodes tied at the cutoff share the remaining budget equally. Every
row is retained in the output. The weights sum to the budget and describe
expected inclusion under uniform selection within the cutoff tie. Graph
support and retention are separate from pMHC assignment and probabilities of
functional validation.

vdjmatch database-evidence
--------------------------

Report literal database presence and two control directions for a declared
full-junction statistic. Supply one raw control; Pgen, mock references and
same-Pgen query draws are computed on demand:

.. code-block:: sh

   vdjmatch database-evidence query.airr.tsv --vdjdb reference.zip \
     --locus TRB --species human --control control.tsv.gz \
     --scope 1,0,0,1 --statistic count --threads 4 --output-prefix presence

The command writes ``presence.database.tsv`` with every original query row,
``database_exact_junction``, ``database_exact_gene_clonotype``,
``database_nearest_edits``, ``database_score``, ``p_reference``, ``p_query``,
``p_both`` and ``database_status``.
``database_exact_gene_clonotype`` pools alleles and requires single supplied V/J
calls. It is unavailable for missing/ambiguous query gene calls. A false flag
means no complete matching gene key was found; an exact junction can still
occur in records with incomplete reference gene annotations. The statistic uses
full-junction unit edits and ignores V/J. ``--scope`` separately enforces
substitution, insertion, deletion and total budgets; otherwise ``--max-edits``
selects symmetric Levenshtein distance. ``--statistic nearest`` (default) uses
negative nearest distance; ``count`` uses distinct matching junctions.
A no-hit query receives both tails and their maximum equal to one;
invalid/mismatched query rows retain unavailable diagnostics.

``p_reference`` compares the observed query against mock references preserving
the selected reference's record counts and one-bit log2-Pgen composition.
``p_query`` compares the observed score against same-Pgen control queries on
the real reference. ``p_both`` is their maximum. Each direction uses
``--mock-replicates`` fresh draws (default 200), seeded by ``--seed`` (default 0).
Exact overlaps stay eligible in random draws. Read abundance is ignored;
control weights count available rearrangement events. Species and chain are
selected separately. Bundled native Pgen models are selected automatically.

``null_query_match_rate`` estimates the probability that a same-Pgen control
clonotype has any match within scope, and ``null_reference_match_rate`` estimates
the corresponding rate against mock references. These ``k/B`` estimates differ
from the ``(k+1)/(B+1)`` score-tail P-values; both counts and denominators are
exported. They are not posterior probabilities of a false specificity.

``--epitope``, ``--evidence-type`` and ``--min-score`` filter the loaded reference
before both calibration directions. Evidence types use the reference's own
declared vocabulary. A custom reference table uses the same loader and its
own selected source records and full-pMHC groups.

``presence.epitopes.tsv`` exports supported fixed-pMHC candidates; an omitted
valid query/target has no hit and both tails equal to one.
``presence.calibration.tsv`` records per-target Pgen strata, source/key counts,
control event counts, scope, statistic, seed, model/native identities and timings.
The control route writes these three flat TSVs, with no JSON calibration input
or output. One native population batch handles query and control draws; mock
references are streamed and reduced. Insufficient control strata raise an error.
Sparse join expansions are checked; native hit allocation remains a resource
limit for broad scopes. Native workers use ``--threads`` and table/BLAS helpers
stay serial. See :doc:`control-calibration` for the derivation and scope of the
conditional-null interpretation.

The advanced legacy ``--null-sample`` route retains its original unconditional
query-null diagnostic and ``database_p``/null-table/manifest outputs. It does not
provide the two new conditional directions. Neither route calibrates the
V-loop/combined VDJmatch score, a winning antigen label or genuine paired
recognition; those require their complete scoring and selection adapters.

vdjmatch reference-coverage
---------------------------

Install ``vdjmatch[diagnostics]`` for the seeded Leiden adapter. Compute database
occurrence coverage at exact-clonotype and Leiden-community resolution:

.. code-block:: sh

   vdjmatch reference-coverage --vdjdb reference.zip --species human --locus TRB \
     --epitope DEMO --geometry levenshtein --scope 1,1,1,1 \
     --nboot 200 --seed 0 --threads 4 --output-prefix coverage-edit
   vdjmatch reference-coverage --vdjdb reference.zip --species human --locus TRB \
     --epitope DEMO --geometry sw --sw-radius 40 --cdr-loops cdr12plus \
     --gap-open 11 --gap-extend 1 --nboot 200 --seed 0 --threads 4 \
     --output-prefix coverage-sw

``DEMO`` and radius 40 illustrate syntax; the command does not select a
scientific radius or a sufficiency cutoff. Supply the intended graph scale.
``--membership-budget-bytes 0`` disables the optional estimated raw/mock
membership abort; its default is 2 GiB. This budget does not change graph
membership, mock draws or reported statistics.
The edit graph uses the declared substitution/insertion/deletion/total budgets;
insertion and deletion budgets must be symmetric for an undirected graph.
SW uses full local BLOSUM62 alignment independently for the full junction and
the selected germline CDR1/CDR2/CDR2.5 loops, summing
``SW(a,a)+SW(b,b)-2*SW(a,b)`` across loops. ``--cdr-loops cdr12`` omits CDR2.5;
``junction`` explicitly requests junction-only SW. There is no trimming, stem4
or bounded-kernel substitution. Germline templates reuse the existing allele
resolver and flagged complete co-locus V-template imputation. Original V calls
and clonotype identities remain retained alongside the imputation flags. Gaps cost
``gap_open+(length-1)*gap_extend`` in raw BLOSUM62 score units.

Vertices are distinct full-junction/V-call/J-call keys, with supplied alleles
retained. Every valid source occurrence remains an abundance count. Leiden
uses unweighted undirected graphs, RBConfiguration modularity, the explicit
``--leiden-resolution`` (default 1), a stable seed and iterations until stable.
Isolates remain singleton communities. Organism, chain and full pMHC stay
separate. ``--targets-from-sample`` uses the same compatible-union reader as
``reference-structure``. ``--reference-population`` has the same curation choices.

The five final TSVs are ``.populations.tsv`` (source/retained/excluded counts),
``.communities.tsv`` (vertex keys, occurrence counts and memberships),
``.edges.tsv`` (vertex IDs and the inclusive ``distance_ceiling``, not exact
edge distances), ``.coverage.tsv`` (Chao1 richness, coverage, unseen mass,
unseen-type fraction and entropy) and ``.rarefaction.tsv`` (richness and coverage
against occurrence effort, with uncertainty). The latter also supplies richness
against coverage without an additional calculation. See :doc:`selection-information`
for the estimators. The manifest records inputs, model/source/native identities,
geometry, partition parameters, seeds and versions. To reproduce seeded
coverage interval endpoints, use the recorded NumPy version as well as the
seed. Different NumPy versions can produce different finite bootstrap draws.
Missing V/J calls remain explicit in the exact key; full SW with germline
loops requires resolvable V.

Add ``--control RAW_CONTROL --mock-replicates 200`` for Pgen-matched reference-size
control populations, using the same event-slot law as the motif diagnostic.
Each mock gets its own graph partition; each population's occurrence bootstrap
then holds its complete partition fixed. One native graph batch per invocation
serves all real/mock populations, with unique search keys shared during that
operation. Full SW emits bounded sparse native hits within each fixed population, without
a dense control matrix. The CLI spools edge chunks to temporary population files,
loads one sorted population for Leiden, and removes scratch files on exit. The
final edge table retains every edge. The default ``--pair-budget 2000000`` limits candidate
pairs before search: within-population unordered pairs for sparse SW, union
unordered pairs for indexed edit search, and query-by-union pairs for the knee
count traversal. Raise it explicitly
for a declared larger workload. Memberships, graph
expansion and Chao bootstrap buffers have separate allocation guards. A small
synthetic check does not establish full-cohort time/memory acceptance.


vdjmatch reference-density
---------------------------

Export kth-other-clonotype SW distances and pooled epsilon knees without
refitting communities:

.. code-block:: sh

   vdjmatch reference-density --vdjdb reference.zip --species human --locus TRB \
     --epitope DEMO --cdr-loops cdr12plus --threads 4 --output-prefix density

The default neighbour orders are 1, 2, 5 and 10; repeat ``--neighbor-order K``
to choose others. All orders share one native cumulative-count batch. Distinct
full junction/V/J clonotypes are neighbours only within the same exact pMHC;
self is counted once and excluded by the condition ``count > K``. Zero-distance
ties remain neighbours. Unresolved geometry, insufficient neighbours and missing
confirmed knees have explicit null/status outputs. Knees pool the selected
species/chain distances across its exact pMHC groups. This diagnostic leaves the
community graph's existing k=1 radius rule unchanged.


vdjmatch reference-pairing
---------------------------

Join genuine linked TRA/TRB observations to fixed real community memberships:

.. code-block:: sh

   vdjmatch reference-pairing --vdjdb reference.zip --species human \
     --epitope DEMO --geometry sw \
     --alpha-communities alpha-sw.communities.tsv \
     --beta-communities beta-sw.communities.tsv --output-prefix pairing

The command verifies each community table and companion manifest against the
reference, species, chain, geometry and population policy. Joins retain exact
pMHC and junction/V/J keys. Outputs separate complex links, distinct paired
clonotypes, community pairs and all marginal chain clonotypes, including unlinked
and unavailable memberships. Pairing fractions report source-record and
clonotype denominators separately; missing linked evidence leaves marginal
support intact. Compatible-MHC union tables are rejected.



vdjmatch reference-diagnostics
------------------------------

The classification unit is species/chain/epitope. This command pools all MHC
contexts by default, labels each epitope with the most frequent observed MHC-A/B
pair across both chains, and requires at least 30 valid source records per chain
(``--min-records``). Ties use lexical order; MHC class is the mode within the
chosen pair. Original MHC fields remain in source provenance. The small epitope
tail is reserved for C-index and rarefaction continuum, not singleton profiles.
Flat ``.eligibility.tsv`` and ``.epitopes.tsv`` record counts and labels.

The standalone structure, coverage, density and pairing commands accept
``--epitope-profiles`` for the same pooling/eligibility rule. Their legacy exact
MHC behavior remains available for earlier calculations.

Run all four motif views and both occurrence/community geometries in one fresh
invocation. The raw control, native Pgen and immutable event-pool preparation
are shared in memory only for that invocation; no computed intermediates are saved or reused.

.. code-block:: sh

   vdjmatch reference-diagnostics --vdjdb reference.zip --species human --locus TRB \
     --epitope DEMO --control raw-events.tsv.gz --motif-mode all --geometry both \
     --sw-radius-knee --cdr-loops cdr12plus --pair-budget 8000000000 \
     --mock-replicates 200 --nboot 200 --seed 0 --threads 12 --output-prefix diagnostics

``--sw-radius-knee`` selects one radius from the real reference only. Each
modeled full-junction/V/J vertex contributes its nearest other vertex's full
SW distance within its full pMHC stratum. The distances are pooled over the
selected species/chain reference, sorted, and passed to the existing convex
Kneedle helper (S=1, strongest confirmed interior knee, no smoothing). Singleton
strata and unavailable V loops have no nearest distance. If no knee is confirmed,
the command fails rather than inventing a radius. The selected radius remains
fixed for all matched controls. It is a geometric diagnostic, not a specificity
or adequacy threshold. Numeric radii from other geometries cannot be transferred to raw
SW units.

The reference nearest distances and full strata are exported as ``.sw.knee.tsv``.
Other coverage outputs receive ``.levenshtein`` or ``.sw`` prefixes; structure
outputs retain the main prefix. All four motif views are explicitly labelled.
The sparse-hit and compressed-bootstrap routes require native seqtree and
vdjtools builds exposing those capabilities; version strings alone do not
establish that support.

vdjmatch reference-rule-scores
------------------------------

Rebuild all 15 retained fixed-rule scores from raw VDJdb for one species and
chain (or genuine paired receptors with ``--locus paired``), pooling MHC by
epitope. Eligibility uses valid source records before
exact-hit filtering; sparse labels remain search candidates. Models remain
fixed. Unresolved V calls receive the fixed co-locus template used by
``evidence``, with original V/J query identities and imputation flags retained.
Unavailable junctions and absent linked target populations remain explicit.

.. code-block:: sh

   vdjmatch reference-rule-scores --vdjdb reference.zip --species human \
     --locus TRB --threads 4 --output-prefix fresh-rules

``fresh-rules.scores.tsv`` contains every winning label, tie and no-hit for
``score-confusion``. ``fresh-rules.continuous/`` contains flat Parquet parts
for every query, eligible epitope and scorer, including unavailable cases.
Queries, complete known truth memberships, target eligibility and a source/raw/
native/output hash manifest accompany these tables. Existing output paths are
rejected. Add ``--components --germline-background PRIOR`` for the six retained
single-chain components (21 scorers total). Supply the accepted matching density
``--control`` except for the bundled human TRB control; the prior is always
explicit. These raw model inputs are hashed before and after scoring.
Add ``--kernel-only`` to export just the six retained current stem4 kernel
alternatives from one native traversal, using the fixed VDJdb-other background.
This skips the fixed rules and historical components. The geometry is unchanged:
BLOSUM62, trim3 junction ends, stem depth4 and the standard kernel ladder.
These are continuous relative evidence scores; they have no transferred
P-value or E-value calibration. All six exports exactly match the detailed
``evidence`` CLI under the same MHC-pooled population.

For a baseline-preserving candidate, add ``--v-model-policy resolved-first``
with ``--kernel-only``. Queries whose original V calls resolve use the fixed
original resolved-allele reference population; queries with unresolved V calls
use the fixed extended imputed population. Paired queries require both original
V calls to resolve for the first model. Original query identities, every eligible
case and explicit unsupported target models remain in the exports. Synthetic
fallback alleles therefore cannot alter established resolved-query rankings.
This deliberately forgoes unresolved-reference support for resolved queries.
Each population uses one native batch; neither model is refitted per query.
The default remains ``extended``. The manifest records the policy; existing
extended-model final-call calibration does not apply to ``resolved-first``.

``--position-profile PROFILE.tsv`` with ``--kernel-only`` scales substitution
costs per junction column instead of weighting every column equally. The file is
a TSV of ``locus``, ``side``, ``offset`` and ``multiplier``. ``side`` is ``cys``
for offsets counted from the conserved Cys104 anchor and ``fw`` for offsets
counted back from Phe/Trp118; both sides are required for a declared locus and
each runs contiguously from offset 0. The last declared offset is the pooled
core, reused by every deeper position, as in the end-anchored
``position_significance.tsv``.

The two sides combine by **minimum**, the convention of the end-anchored
``significance_weights`` whose ``omega = 1 - max(p_same_V, p_same_J)`` says the
same thing about costs rather than proximities: either anchor's germline
constraint is enough to hold a column down. The two counts therefore converge
once the junction is longer than the two declared depths, when every interior
column carries the minimum of the two pooled cores. Anchoring at both ends rather than tabulating
``(length, position)`` is what makes the file estimable and complete: valid human
TRB carries 105,677 source records over 29 junction lengths, 12 of which hold
fewer than 30 records each and 6 exactly one, so a per-length table would both
demand numbers no cohort supports and silently miss any length it did not
enumerate. Pooled anchor offsets cover every length, including unseen ones.

Multiplier ``1`` leaves a column unchanged, so an all-ones profile reproduces the
unweighted scores exactly. Only CDR3 substitutions are scaled: gaps, V-loop
offsets and stem offsets are not, and the search radius and cutoff ladder stay
derived from the substitution-matrix maximum. Normalising the file to mean 1
over scored positions preserves average nominal cost scaling. It does not
preserve neighbour identities: substitutions at upweighted positions become
more costly, while downweighted positions become cheaper. Only an all-ones
profile guarantees equivalence with the flat geometry. The manifest records the profile hash, its anchor depths
and its multiplier range. This is an opt-in experimental geometry; the default
and its calibration are unchanged. Explicit matrix and profile files are both
hash-bound and checked for changes during scoring.

.. code-block:: sh

   vdjmatch reference-rule-scores --vdjdb reference.zip --species human \
     --locus TRB --kernel-only --matrix blosum62 \
     --position-profile contact-mask.tsv \
     --reference-population curated-benchmark --min-records 30 \
     --threads 8 --output-prefix arm-contact

``--class-policy MODEL/reference-policy.tsv`` exports only the experimental
``reference_class_policy`` scorer. It is exclusive with ``--components`` and
``--kernel-only``. The sibling ``manifest.json`` must bind the policy table hash,
its reference-only provenance, the existing ``FAST_ROUTES`` and the same raw
reference identity. Both model files are hashed before and after fresh scoring.
The annotation default is unchanged; no query labels fit or tune these routes.

Existing fixed-rule and kernel traversals supply V and core-exact3 scores plus
``kernel_v_bounded`` as the configured default. The unchanged
``apply_reference_policy`` selects V for ``v_only``, exact3/V for ``motif_only``,
exact3 for ``v_and_motif`` and the configured default otherwise. Missing tail
profiles, unavailable components and paired routes retain the existing finite
default behavior. Kernel zero/no-hit support stays unchanged. No cross-axis
fusion or component P/E transfer is introduced; final calibration remains open.

Every valid tail model participates in winner selection. Eligibility restricts
query sampling and continuous exports, so an unprofiled tail can win or tie
against primary labels. Continuous parts include ``reference_class``,
``selected_score_column`` and ``policy_status``; ``.policy-audit.tsv`` counts
these states over all query/target coordinates, including tails and unavailable
models. Only routed component columns are retained during traversal; the other
component scores are not exported as new results.

.. code-block:: sh

   vdjmatch reference-rule-scores --vdjdb reference.zip --species human \
     --locus TRB --class-policy MODEL/reference-policy.tsv \
     --threads 4 --output-prefix fresh-class-policy

In paired mode, eligibility uses the maximum valid chain source-record count;
``paired_source_records`` reports genuine complete complex observations
separately. Eligible labels without linked references remain explicit null
coordinates. Pair query identities retain both junctions and supplied V/J calls.
The fixed-rule and current-kernel exports score the complete-pair component;
native marginal evidence and label fusion remain separate. Historical
``--components`` supports single chains only. These exports do not establish
final-call calibration or the complete manuscript resource gate.

vdjmatch score-confusion
------------------------

Reduce complete scorer candidate outputs to one-vs-other annotation-retrieval
confusion tables. This command does not score receptors, refit models or choose
thresholds. Benchmark score producers must filter matching exact hits only and
retain fixed reference models. Ordinary exact-retained annotation is a separate
population.

.. code-block:: sh

   vdjmatch score-confusion candidates.tsv --truth truth.tsv \
     --profiles profiles.tsv --threads 0 --output-prefix retrieval

Candidate columns are ``species,locus,query_id,epitope,scorer,score,supported``.
Scores increase with evidence; ``supported`` is an explicit Boolean. Every
scorer must represent every truth query in every supplied context, including
no-hit rows (null epitope/score, false support). Truth columns are
``species,locus,query_id,epitope`` with every known membership retained.
Multiple truth labels are allowed. All supported finite maximum-score labels
win, including exact ties. Unsearched or unsupported queries cannot disappear.

``retrieval.confusion.tsv`` gives TP/FN/FP/TN, accuracy, balanced accuracy and
MCC per scorer and pooled epitope with at least 30 valid source records.
Undefined denominators produce null metrics. All query, positive/negative,
no-hit and tied-query counts are explicit; ``retrieval.calls.tsv`` retains
winning labels and no-hit dispositions. When full index profiles are supplied,
the metric table includes alpha, beta and joint marginal classes for plotting.
An other-class retrieval label is not proof of experimental nonbinding.

Paired target eligibility requires at least one chain with 30 valid source
records, before exact-hit exclusion; two smaller chain counts cannot be added
to qualify a target. ``valid_source_records`` then reports both chains' total
source observations and ``eligibility_chain_max_records`` names the qualifying
quantity. Missing marginal chains remain explicit in joint class metadata.

``retrieval.class-groups.tsv`` supplies the heatmap summaries: alpha classes
for TRA scores, beta classes for TRB scores, and joint classes for paired scores.
Organism species and core3/full20 definitions remain separate. Mean and median
accuracy, balanced accuracy and MCC give every epitope equal weight; minimum,
maximum and the number of defined epitopes accompany each. Exact summed
confusion counts and query-target appearance counts remain available. A null
or nonfinite metric contributes no defined value and is not replaced by zero.
The individual-epitope confusion table is always retained.

Class means also include an Efron nonparametric bootstrap, controlled by
``--nboot`` (default 1000, minimum 200) and ``--seed`` (default 0). Each
replicate samples N epitope units with replacement from the N observed epitopes
in that class group. The same multinomial multiplicities apply across scorers
and metrics. Scores, reference models and class memberships stay fixed: the
estimand is the conditional class-group macro mean, not uncertainty in model
training or class selection. Graph edges, overlapping motif tokens and repeated
source records are not treated as independent bootstrap units.
``bootstrap_se_*`` uses sample standard deviation (ddof=1), ``bootstrap_bias_*``
is bootstrap mean minus observed mean, and ``bootstrap_lo_*``/``bootstrap_hi_*``
are 2.5/97.5 percentiles. ``bootstrap_valid_*`` and ``bootstrap_status_*`` retain
undefined-resample information. Intervals are unavailable if fewer than two
epitopes have a defined metric or any replicate is undefined; no zero fill or
silent rejection of resamples is used. This empirical bootstrap is separate
from label-permutation nulls, control draws without replacement and the Chao
augmented-assemblage law used for unseen-taxon coverage.
Method: `Efron (1979), Bootstrap Methods: Another Look at the Jackknife
<https://doi.org/10.1214/aos/1176344552>`_.

Linked-first paired labels
~~~~~~~~~~~~~~~~~~~~~~~~~~

``paired-labels paired-evidence.tsv.gz --selection selection.tsv
--input-manifest native.manifest.json --output-prefix labels --threads 4``
reduces existing all-target stem4 VDJdb-other kernel outputs without rerunning
search, controls or models. Positive finite linked evidence retains every
linked maximum peptide. Only absent linked support permits the union of
alpha/beta maximum peptides; disagreement remains ambiguous. This label policy
does not compare raw magnitudes across axes or change the any-call scalar.
Native maxima, tie counts and lexical winners must match the evidence exactly.
The reader projects maximum rows before streaming collection.

``.calls.tsv`` repeats unchanged native query metadata for every selected
peptide, or emits one null-label row for no support. ``.scores.tsv`` is accepted
by ``score-confusion``: its score is a selected-label indicator (1, otherwise
null), **not continuous evidence for AP/ROC, a probability or calibrated
confidence**. The manifest pins inputs and sources; existing any-call
calibration does not establish confidence for this label policy.


Strict repertoire enrichment
----------------------------

``bet`` evaluates each repertoire independently against fresh
Pgen-matched real-control draws. The metadata TSV must have unique ``sample_id``
and ``path`` columns; paths resolve relative to the metadata file. Input counts
are read counts. Source receptor records and their counts remain distinct even
when their amino-acid junctions coincide. Invalid amino acids and other loci are
counted in the ingestion table; noncanonical anchor residues and zero model Pgen
do not themselves discard records. Same-gene V alleles are pooled. Missing or
unresolved V uses the label-independent observed V-gene mode, falling back to the
bundled model mode; missing locus uses the requested locus. Original source calls
remain in the raw input, and imputed-record counts accompany ingestion. Control
event identities retain distinct original missing-gene keys while preserving the
established allele-pooled event law for complete inputs.

.. code-block:: console

   vdjmatch bet samples.tsv --vdjdb reference.zip \
     --control control.tsv.gz --species human --locus TRB --threads 4 \
     --mock-replicates 200 --seed 0 --output-prefix fresh

The reference index is built once. One native batch searches each real repertoire
or each freshly drawn mock, with full-junction Hamming distance at most one and
matching V genes (alleles pooled). Only one repertoire is loaded at a time; the
whole control bank is never searched. Sample seeds are the requested seed plus
the zero-based metadata row number and are recorded in the manifest. Ordinary
exact reference evidence remains present. A receptor contributes once per full
pMHC regardless of repeated reference observations. Both matched receptor-record
counts and their summed read counts are compared with the mock distributions.

Every mock has the source repertoire's record count, the same rounded-log2-Pgen
histogram and the same read-count multiset within every bin. Bins follow the
floored rule ``round(log2(Pgen + 2**-60))``, with ties to even, applied
identically to real and control probabilities. The existing
control-event slot sampler draws without replacement, then randomly assigns the
source count roles. An absent or undersized bin fails explicitly; it cannot be
remapped or fixed by dropping source observations. Zero Pgen falls in bin -60.
Pgen bins use inclusive Hamming≤1 full-junction probability by default.
``--pgen-mismatches 0`` selects exact-sequence probability; the supplied
feature bank and fresh calculations must use the same definition.
``--pgen-features`` accepts the validated durable control feature bank with the selected probability definition; only
additional query masses are computed, in memory, without writing a feature cache.

Outputs are ``.summary.tsv``, ``.mocks.parquet``, ``.matching-audit.tsv``,
``.ingestion.tsv`` and ``.manifest.json``. Each endpoint's empirical upper-tail
P-value is ``(1 + number of mocks at least as large as observed)/(B + 1)``, with
``B`` mocks. At 200 mocks its minimum is 1/201. Lower/upper fields are the central
95% mock interval, not a confidence interval over biological donors. Enrichment
ratios are undefined when the mock mean is zero. No detection threshold,
multiple-testing correction or comparison between samples is imposed.

The manifest pins raw inputs, source/native bytes, model inputs, prepared-feature
identity, model-preprocessing source hashes, seed, stages and output hashes. Use an external summed-process-tree RAM
monitor for a large research cohort; this command does not reuse predictions,
mock samples or fitted nulls from another run. Row-preserving tcR input uses the
owning vdjtools ``read_mitcr(collapse=False)`` capability when available.

For durable probability preparation, ``pgen INPUT --features-only`` writes the
unique columnar ``.features.parquet`` bank and manifest while omitting the large
row-wise TSV. Existing probability columns are ignored. ``--mismatches 0`` and
``--mismatches 1`` produce separate, explicitly defined probability banks using
vdjtools; the normal row-wise output remains the default.

Streaming complete kernel evidence
----------------------------------

``evidence INPUT --vdjdb REFERENCE --locus paired --all-targets
--evidence-only --stream-evidence --gzip-evidence --output-prefix fresh``
uses the existing native batch consumer. Every detailed evidence field and
full pMHC row is retained. Selection, ties, competing scores, exact-hit policy
and radius-based query dispositions match the retained-table workflow. Rows
follow native execution order; compare or join by query/full-pMHC keys.

Paired streaming emits the linked ``.enrichment.tsv.gz`` and independent
``.TRA.enrichment.tsv.gz`` / ``.TRB.enrichment.tsv.gz`` tables, plus unchanged
compact selection and query tables. It omits the eagerly merged
``.paired-evidence`` table; all three complete axes remain available.
Marginal-only targets remain present. This changes storage, not scoring,
model populations or zero-background semantics. The retained detailed path
fails at8GB of accumulated table buffers and directs large jobs to streaming.

``examples/profile_cli.py`` retains summed RSS measurements and enforces its
memory cap against the larger of RSS and macOS physical footprint per process.
The latter includes compressed/swapped allocations; RSS alone can miss an
overflow. Resource reports expose both totals.

Missing control gene metadata
-----------------------------

V-aware control-event preparation imputes a missing V/J call with the selected
population's modal supplied call (lexical tie-break), or the bundled vdjtools
model mode when no call is supplied. Original normalized gene annotations remain
part of event identity before weights are aggregated. Affected outputs carry
``v_imputed``/``j_imputed`` indicators. Analytic control ingestion retains these
records for imputation. Input files and source event weights remain unchanged.
Explicit conflicting locus annotations still fail validation.

Fresh reference matching
------------------------

``match --fresh-reference`` builds its native index directly from the raw
reference in memory, bypassing prepared bundles without reading or writing them.
It supports the existing fixed and graded-ball modes, including exact-hit
exclusion, and records the fresh-reference policy in each output manifest.

With ``match --search-mode ball --no-hit-table``, reference observations are
expanded and reduced in bounded blocks of complete queries after the same one
native full-population search. Candidate values, exact-hit filtering and no-hit
calls are retained. This avoids retaining the full wide reference-hit table;
native hit memberships are still held until their blocks are consumed, so actual
whole-process-tree memory must still be measured for a large cohort.

For epitope-only reference diagnostics, ``match --fresh-reference
--epitope-profiles`` pools MHC contexts and annotates each species/epitope with
its modal observed MHC pair across both chains. All valid tail labels remain
in the fixed model (internal minimum one record); query eligibility is selected
separately. Original MHC fields remain in source metadata and the manifest
records the pooling rule and inventory. Ordinary matching keeps full pMHC.

Hard-gene reference diagnostics also impute missing/ambiguous reference calls
once for the fixed locus population, retaining original calls, flags, source
identities and junctions. All queries share that same annotation view; neither
exact-hit exclusion nor query membership changes reference model counts. The
ordinary source model remains unchanged.

Reference-null repertoire enrichment (M3)
-----------------------------------------

``bet --null reference`` holds each observed repertoire fixed
and replaces the epitope-reference receptors with fresh Pgen-matched controls.
The older ``--null repertoire`` mode above retains its original semantics.
The reference-null defaults are curated references and exact marginal
full-junction Pgen; the historical mode retains all-valid references and
Hamming-one Pgen. Neither mode transfers per-hit annotation confidence into a
sample-level P-value.

For deep repertoires, retain the precision-oriented default: full-junction
Hamming distance at most one with exact allele-pooled V matching. Real and mock
references use the same search rule. Broader radii can substantially increase
background matches; a per-clonotype low-false-positive threshold is not a
calibrated repertoire-level cutoff. ``--mismatches 0`` provides exact-junction
matching when explicitly required.

.. code-block:: console

   vdjmatch bet samples.tsv --null reference \
     --vdjdb reference.zip --control control.tsv.gz --locus TRB \
     --mock-policy pgen --pgen-mismatches 0 --mismatches 1 \
     --mock-replicates 200 --seed 0 --threads 4 \
     --significance both --nominal-alpha 0.05 --fdr-alpha 0.1 \
     --fdr-family cohort --output-prefix reference-null

Metadata has unique ``sample_id,path`` rows. Bulk samples are reduced to unique
junction/V/J/locus keys, summing their abundance. ``--locus paired`` reads linked
long-form AIRR input with ``pair_id`` on every row, including orphan chains;
``--control`` and ``--pgen-features`` then refer to TRB, and ``--control-tra`` and
``--pgen-features-tra`` supply TRA. Chain rows of a receptor must carry identical
abundance. An observed receptor supports a target if any available chain matches;
it contributes once even if both chains or several reference records match.
This is a separately calibrated union-support statistic, not the linked-first
paired annotation score. Single-chain reference support is never vetoed by
missing linked references.

``--mismatches`` selects full-junction Hamming distance zero through three;
V genes always match after allele pooling and ``--match-j`` also requires J.
``--epitope PEPTIDE`` can be repeated to declare a target panel before scoring;
full MHC context remains separate. Exact annotation hits remain included.

Four reference mock laws are available:

* ``pgen`` draws from pre-binned control event slots with replacement. Reference
  Pgen below the smallest control bin uses that smallest bin. Repeated
  clonotypes and incidental target-key matches remain eligible.
* ``pgen-distinct`` reproduces the historical exact-bin law. It draws distinct
  junction/V/J keys without replacement, excludes target keys and gives each
  eligible key equal weight.
* ``pgen-vj`` additionally retains the source V/J composition in each bin.
* ``pgen-different-v`` changes each source V and excludes every junction in that
  target. Source-V strata are visited in fresh random order; eligible keys are
  sampled without replacement. This sequential conditional law is not uniform
  over every possible constrained assignment.

For ``pgen``, event multiplicities are retained; read abundance is not a control-event weight. Conditional policies retain their distinct-key sampling. Different
receptor identities do not guarantee absence of a similar motif: random motif
neighbours remain eligible. Infeasible conditional policies produce explicit
``untestable_null`` target rows with a reason. Observed hits remain available;
null summaries, P/q-values and binary calls are missing. These hypotheses remain
nonrejectable members of the declared BH family. The ``pgen`` lower-bin clipping
is specified above; conditional policies do not widen bins. The same mock
corpora are drawn for every sample using a fixed seed and
separate locus streams, supporting a consistent longitudinal comparison.

``--significance none`` (default) emits no binary call. ``nominal`` uses the
primary unique-receptor P-value and positive excess; ``bh`` adds BH-adjusted
``q_receptors`` and calls; ``both`` retains both alternatives. ``--fdr-family
cohort`` adjusts all sample/pMHC tests in this invocation, while ``target`` adjusts
samples separately within each full pMHC. Neither accounts for testing several
mock policies; comparing policies is an explicit method-development analysis.
Abundance P-values remain separately labelled, not alternate primary calls.
At 200 draws, the smallest possible P-value is 1/201; choose replication before
analysis with the declared test family in mind.

Outputs: ``.summary.tsv`` (including all no-hit targets), ``.mocks.parquet``
(aggregate null counts), ``.hits.tsv`` (real matching receptor/chain keys),
``.reference-audit.tsv`` (source records and distinct keys per Pgen bin),
``.ingestion.tsv`` and ``.manifest.json``. The manifest records the null law,
options, reference population, raw/model/software hashes and stage durations.
A zero mock mean gives an undefined enrichment ratio; observed and expected
counts and excess remain available. Mock quantiles are not donor-level confidence
intervals. Dextramer assignments and HLA compatibility are external assay evidence;
missing assay results must not be interpreted as binding-negative labels.

TCRnet-filtered repertoire matching
-----------------------------------

``repertoire-tcrnet`` is an independent counts-and-assay-support comparison. It
uses the existing ``vdjtools.overlap.tcrnet`` test on each sample/locus and each
full-pMHC/locus reference population. The TCRnet neighbourhood is Hamming<=1;
filtering requires its BH q-value below ``--tcrnet-fdr`` (default 0.1) and
observed degree above background expectation. The target self-hit is removed;
exact background hits are retained. These are filtering probabilities, not
repertoire probabilities.

.. code-block:: console

   vdjmatch repertoire-tcrnet samples.tsv --vdjdb reference.zip \
     --control control.tsv.gz --tcrnet-fdr 0.1 --scope 3,1,1,3 \
     --threads 4 --output-prefix filtered

The default flexible matching scope permits at most three substitutions, one
insertion, one deletion and three total edits. Existing VDJmatch/VDJAM matching
retains all supported reference hits and reports its distance score; it does not
force a top label or turn distance into confidence. V equality is optional with
``--match-v``. Freeze the scope before evaluating a cohort; this is not a
threshold sweep or a replacement for precision-oriented reference-null testing.

``--locus paired`` requires ``--control-tra`` plus ``--control`` for TRB and
non-null ``pair_id`` for every input chain, including orphans. Junction filtering
restores all original gene variants and paired identities. Each receptor counts
once per pMHC if any retained chain matches. The denominator always includes
the original eligible receptors, including filtered and unmatched receptors.

Outputs are ``summary.tsv`` (raw/retained/matched counts), ``hits.tsv``,
``sample-filter.tsv``, ``reference-filter.tsv``, ``ingestion.tsv`` and a frozen
input/source manifest. Targets removed entirely by filtering retain zero-match
summary rows. No repertoire P/q-values or significant-call columns are emitted.
No Pgen probability is used in this mode; bundled gene-imputation models are
identified separately when recording normalization provenance. Empty mock
results are not assumed by construction.


The ``repertoire-tcrnet`` hit table contains one row per receptor, pMHC, chain
and query junction, with the minimum matching distance in ``score``. Detailed
reference observations remain available through ``Annotator.hits``. The CLI
writes each sample's compact hits and filter audit directly to its final files;
a completed manifest is required before treating those files as successful output.

Compiled-reference-panel repertoire calculation
-----------------------------------------------

``repertoire-exact`` uses current isalgo models and the
shared vdjtools model/species/locus-calibrated Q by default. Human TRA/TRB Q is
3.47/6.59; mouse TRA/TRB Q is 4.25/5.36 (display rounded). Full coefficients and
model-hash checks belong to vdjtools. ``--selection-q`` overrides Q and
``--source`` selects a model explicitly. Uncalibrated sources require explicit Q.
External ``joint_pgen`` assets require explicit ``--selection-q`` or ``--legacy``;
a model-specific factor must not silently transfer to an unknown probability
scale. Generated V/J counts must come from the selected recombination model.
Resolved source, factor and factor origin are recorded in the manifest.

``--legacy`` preserves the compiled probability convention with Q=1 and the
historical human OLGA source (mouse: isalgo/ARDA alias). With exact
matching, its sample V/J usage counts include source rows with noncoding
junctions, as in the original notebook. Historical trained
parameter sets require their original pinned version. The legacy compiled
reducer remains available separately in the library.

``repertoire-exact`` preserves the original bulk-repertoire counting unit:
source clonotype rows and their summed reads, matched by exact junction/V/J.
Multiple source rows with the same amino-acid/V/J key remain distinct records.
One batched join counts all freshly sampled reference panels per sample.

Optional ``--matcher hamming --mismatches 1`` changes junction membership
while preserving exact V/J, sampling and statistics. Exact is the default.
Multiple matching references count a source row once per panel. Outputs include
``normalized_clonotype_matches = matched_records / sample_clonotypes / epitope_clonotypes``
and ``matched_read_fraction = matched_reads / sample_reads``, with all three
integer denominators explicit in real/mock counts and summaries. Each source
clonotype row is one sample clonotype under this bulk reproduction contract.
Real/mock panel sizes are equal; these fixed per-sample scale factors leave
upper-tail empirical P-values unchanged. Noncoding
junction rows are dropped by the standard input filter before counting.
Direct ``--matcher blosum62`` and ``--matcher positional-blosum62`` use
``--radius-factor``: the inclusive substitution budget divided by the maximum
full-alphabet BLOSUM62 substitution penalty. The positional preset uses the
existing mean-one end-anchored profile at its fixed native scale100; the radius
is relative to the neutral positional weight. Weights are not fitted here.
Both use at most three substitutions, no indels and the original exact V/J
predicates. The native integer budget is rounded down; a sub-integer budget
becomes exact matching. Only the dimensionless factor is selected.

Fuzzy kernel comparisons use the existing ``stem4`` and ``gapblock`` modes
of reference-null ``bet`` described below.

``--matcher stem4 --min-score THRESHOLD`` applies the existing fixed stem4
scorer with an explicit positive dimensionless threshold (strictly greater).
It uses the same original joint-Pgen panels and statistical reducers as exact
matching. All cohort queries share each real/mock model; other-peptide
reference observations remain fixed, including conflicting metadata. Target
selection restricts scored outputs, never the background model. The preset
retains its existing V-loop weighting and does not add a hard J predicate.
It uses production V geometry imputation rather than dropping unresolved
reference rows; original V identities remain in the model keys.
Exact and Hamming keep their original V/J predicates. Geometry, positional
weights, decay and ladder parameters are not fitted by this command.

A fixed-radius support bound avoids unnecessary complete-score calculations
for thresholds above ``exp(-1)``. For a target with ``N`` unique scoring keys,
let ``c`` count keys within the existing radius, equal to the kernel scale.
Because background denominators are at least one and V weights at most one,
``score <= c/N + (1-c/N)*exp(-1)``. One native batch counts support across
real/mock panels. Using panel-union counts and the smallest target population
only loosens this bound. Queries are skipped only when the bound is below the
chosen threshold; full reference models, outer ladders and zero-output rows
remain unchanged. Temporary eligibility uses ``Q*B`` Boolean entries for ``Q``
query keys and ``B`` real/mock panels; native count chunks stay below256MiB.
This shortcut changes no score or statistical cutoff and provides no universal
runtime bound. Thresholds at or below ``exp(-1)`` retain the complete route.

The probe table contains ``junction_aa``, ``v`` and ``j``. Optional
``joint_pgen`` values are an explicitly supplied gene-masked probability asset;
otherwise the command computes joint probabilities with the native model,
summing compatible V/J alleles. ``--pgen-mismatches 0`` is the exact default; ``1`` requests the native
inclusive Hamming-1 joint mass, independently of the matching predicate.
Neighbourhood mass requires fresh computation rather than an unlabelled
external probability column. It is an explicit comparison, not an automatic
calibration improvement. The original AA-only maximum reducer and
within-V, add-one J-usage correction define the strata, with the compiled
notebook's ``2**-80`` floor. Model V/J counts are a separate ``v,j,records``
table from the generation model, not experimental read counts.

Probe-only V/J keys receive the same add-one count in each count population.
For a reference build containing genes absent from the chosen recombination
model, ``--allow-missing-model-genes`` retains the calls and records zero joint
mass for those keys. The existing AA-only maximum and probability floor still
apply. ``missing-model-genes.tsv`` and the manifest record the affected keys;
this option uses fresh native probabilities and model counts, not a selected
profile or an external probability asset. Without it, unknown model genes
remain an explicit error.

.. code-block:: bash

   vdjmatch repertoire-exact samples.tsv --vdjdb reference.zip \
     --control probes.tsv --model-vj-counts model-vj.tsv \
     --epitope PEPTIDE --threads 4 --output-prefix results/reference-panel

Metadata requires ``sample_id,path``. Repeated ``--fdr-group COLUMN`` options
select metadata-defined BH families within each target. Default target labels
retain full pMHC; ``--pool-mhc`` explicitly reproduces the original epitope
union. ``--sampler r`` requires Rscript and reproduces base-R sampling for one
target, preserving probe order. ``--model-informed-prior`` replaces historical
add-one V/J smoothing with one total model-distributed prior observation per V
group, using ``(n_j + p_model(j|V)) / (N_V + 1)`` and retaining raw audit counts.
Zero/missing model mass is sent to the lowest occupied control Pgen bin when
retained. Modern runs default to functional, positive-model-support genes and
positive-mass reference/control keys; ``--include-nonfunctional`` retains them
instead. ``--legacy`` preserves historical inputs and add-one reproduction.
Only V genes absent from the ARDA reference are proposed again through its
existing junction markup; known zero-mass genes are never re-called.
``.source-audit.tsv`` reports source/retained/excluded rows and reads.
``--model-vj-probabilities`` accepts exact ``v,j,p`` model probabilities instead
of generated-model count tables.
For raw marginal Pgen, ``--marginal-pgen`` computes one fresh native batch
over the reference and control junctions using the selected model and
``--pgen-mismatches``. It retains the probabilities in memory. Alternatively,
``--pgen-features PREFIX.features.parquet`` consumes a verified current-model
feature input. Both modes bin the marginal probabilities directly and reject
prior, V/J ratio, Q, AA-only maximum and selection corrections.
``--chao1`` additionally estimates matched source-clonotype richness using
``vdjtools.stats.inext.asymptotic_diversity(q=0,se=False)`` for the real panel
and every mock panel. It exports flat abundance spectra, Chao1 estimates and
the same tail/BH comparisons as the existing endpoints. Zero matches give zero
richness; no internal bootstrap or source-row merging is introduced.
The NumPy sampler uses pre-binned event slots with replacement and clips
reference values below the control minimum to that minimum bin. The R sampler
retains the historical distinct-key law and seeded reproduction.

Both record and read endpoints include complete-zero empirical tails, nominal
P<0.05 and BH q<0.1 positive-enrichment calls. Separate ``original_*`` columns
preserve the compiled notebook's omission of zero-hit mock groups, sample
standard deviations, log2(reads+1) effects and significance calculation.
They are reproduction diagnostics, not interchangeable with complete-zero tails.
Fresh counts, summary, V/J audit, reference-bin audit and input/source provenance
are exported. No calculated mock panels are reused between invocations.

``--selection-q`` scales generation mass through
``vdjtools.model.selection.selection_mass`` before the V/J correction and binning.
The modern default is the checked model-specific factor listed above;
``--legacy`` retains Q=1. Both real and mock keys use the same scaling.
This does not rescale empirical TCRnet control frequencies.

``--selection-profile length`` or ``--selection-profile vj-length`` selects a
shipped model-bound profile. A calibration JSON path is also accepted.
``--selection-profile fitted.json`` opts into a vdjtools coarse length or joint
V/J times shared smoothed length calibration. It supplies global Q unless
``--selection-q`` overrides it. The complete model parameters must match the
report. Fresh native joint mass is multiplied by the fitted shape **before**
the AA-only maximum reducer. The residual within-V J-usage correction divides
by the profile's exact selected V/J marginal; this avoids correcting a fitted
gene preference a second time. The sample retains add-one counts. In this
mode omit ``--model-vj-counts``: the selected model distribution replaces it.
Profiles reject legacy mode and external ``joint_pgen`` assets. A sample V/J
pair outside selected model support raises an explicit error. The manifest
records the profile kind and freezes the shipped parameter asset or supplied report.


Reference-null ``bet`` accepts ``--chain-mode tra|trb|union|intersection|all``.
For bulk single-chain inputs, ``--single-chain-unit junction-vj`` (default)
merges identical amino-acid junction/V/J rows and sums their abundance.
Use ``--single-chain-unit source-row`` when each input row is the experimental
clonotype unit, including distinct nucleotide clonotypes with the same amino-acid
junction. This preserves each retained row in the clonotype denominator and
matched count; abundance is unchanged. The manifest records ``receptor_identity``.
This option requires the reference null and is rejected for paired inputs, whose
identity remains ``pair_id``.

Target selection with ``--epitope`` restricts reported cases only. The complete
eligible reference remains the fuzzy scoring model, and mock panels are drawn
for that same complete population. Selecting a target therefore preserves its
raw score and empirical tail probability from an otherwise identical all-target
run. BH correction still uses the explicitly selected testing family.

The chosen rule is applied to real and every mock panel through
``vdjtools.sc.chain_support``. Union retains orphan support; intersection requires
both chains of the same observed receptor to support the same full target.
This is target-level chain evidence and does not imply a linked reference pair.
The default union preserves existing behavior; the raw receptor denominator
includes unmatched and orphan receptors in every mode.


For asymmetric paired evidence, use ``--tra-matcher stem4 --mismatches 1
--chain-mode intersection --locus paired`` with both control populations.
TRB retains strict V-matched Hamming lookup; TRA uses the existing stem4 kernel
with its fixed geometry and positive-support rule. Every real/mock panel uses
the same combination. Real hits retain ``chain_score`` (continuous stem4 for
TRA, Boolean support encoded as 1 for strict TRB). These are different evidence
units, not probabilities to multiply. Repertoire P-values concern matched
receptor counts/abundance under the chosen combined rule, not individual binding.

Both ``--tra-matcher`` and ``--trb-matcher`` accept ``hamming``, ``stem4``,
``gapblock``, ``blosum62`` or ``positional-blosum62``. Either or both chains may
use a fuzzy matcher. Direct BLOSUM modes require the dimensionless
``--tra-radius-factor``/``--trb-radius-factor`` under the same fixed recipe
as the bulk panel command; they retain exact V and optional exact J.
Their support indicators are distinct from the kernel scores below.
``--mismatches`` controls Hamming arms.
The CLI preserves peptide and MHC fields separately inside each fuzzy model.
It retains reference rows using the production V geometry imputation rule.
API references may supply ``epitope,mhc_a,mhc_b,mhc_class`` alongside
``group_id``; these must map one-to-one to full targets. Without those fields,
group IDs are independent labels. MHC variants of one peptide must retain
the same peptide identity for the existing other-peptide background rule.
Fuzzy ``--tra-min-score`` and ``--trb-min-score`` thresholds apply to the
existing dimensionless kernel score. Keep its fitted geometry, positional
weights and kernel scale fixed. Zero accepts positive support and is a
historical diagnostic, not a precision operating point. Select the score
threshold under the declared calibration contract; do not substitute raw
matrix penalties or transfer a cutoff from another reference/species scope.

``--kernel-scorer vonly-bounded`` uses the existing same-V target-evidence
reducer for either ``stem4`` or ``gapblock``, identically in real/mock panels.
Default ``v-bounded`` retains soft cross-V evidence. Neither changes Hamming
matching, pairing rules or the fixed reference population; the same-V option
requires its own sample-level calibration before recommendation.

See :doc:`scoring` for the accepted BLOSUM62/positional-weighting evidence
and the distinction between positive kernel support and calibrated matching.
``--tra-min-score`` and ``--trb-min-score`` require finite nonnegative values;
support requires a score strictly greater than the selected bound (default zero).
Nonzero cutoffs are rejected for Hamming arms. Real and mock panels use identical
rules and complete fixed reference models. These raw kernel bounds require
separate calibration per geometry and locus; they are not binding probabilities.
The default remains Hamming on both chains.

In this asymmetric mode, ``--match-j`` constrains only the Hamming arm;
fuzzy kernels use their existing soft gene geometry and do not require exact J.

``--chain-mode all`` computes the four chain rules from the same native searches and mock draws.
Summary, mock and hit tables include a chain_mode column. BH correction is
performed separately for each rule within the selected target or cohort family.

Reference-null repertoire enrichment accepts ``--model-source isalgo`` or
``--model-source olga-legacy``. Fresh probabilities, model identity checks and
prepared feature validation use that same family. Set the option explicitly
when reproducing a specific model family.

Prepared Pgen banks require matching vdjtools versions, model assets, probability
options and Python preprocessing/bridge hashes, plus a recorded producer native
SHA256. Exports retain producer/consumer native hashes and native_binary_identical.
Different binaries are accepted under this version-and-source compatibility policy
for portability; numerical equivalence is not established by that acceptance.
Locally modified native code with an unchanged version is not detected by version
matching. Missing producer metadata is rejected.

Reference-null significance reports both unique-receptor and abundance endpoints.
``q_count``, ``significant_nominal_count`` and ``significant_bh_count`` describe
summed abundance (reads in bulk data, supplied cell counts in single-cell data).
Existing unsuffixed call flags describe receptor counts. Each endpoint uses the
selected correction family separately; positive excess is required for a call.

For cohorts that fit in memory, reference-null ``bet --batch-samples``
shares each seeded mock draw and native search across samples. It preserves
per-sample receptor identities, counts, null statistics and the selected BH family.
The default still loads and processes one sample at a time.

``repertoire-exact --discovery-curve`` includes Chao1 and adds matched-source
Shannon effective diversity (lower-tail concentration), inverse Simpson diversity
(lower-tail concentration), and mean whole-library rarefied richness (upper tail). The latter
uses the minimum eligible cohort read depth and a fixed 513-point integer grid;
outputs retain the coarse-grid numerical delta and observed/mock discovery curves.
Use ``--abundance-metrics`` when the analysis also needs the q=0,1,2 iNEXT
table, which compares lower-tail diversity at each
integer matched-read depth supported by all real/mock panels within a library.
It also exports Gini–Simpson (1-1/q2); extrapolated values are excluded.
All endpoints use the same reference mocks and existing FDR families; no-match
libraries cannot receive a positive detection call.

Show the complete reference-null evidence
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

``repertoire-report`` displays the observed endpoint against all 200 recorded
mock values, annotates the primary empirical P value and secondary BH q value, and exports the real/mock effect
ratio. It reads final CLI tables without drawing mocks or refitting inference::

   vdjmatch repertoire-report full.counts.tsv full.summary.tsv \
     --metric curve_mean --output-prefix figures/richness

Outputs include a paginated PDF, page PNGs and an evidence TSV. Install the
``notebook`` extra for Matplotlib. Each sample/target must contain one observed
row (replicate -1), 200 distinct mock replicates and one summary. Report mock
variation as a reference-null distribution, rather than a confidence interval
for the observed repertoire. A mean curve alone does not show significance.
An optional ``sample_label`` in the summary changes figure titles; the evidence
TSV retains the original sample identity for joins and private provenance.
Review that table separately before sharing it.

Mean rarefied matched richness measures excess discoverable source clonotypes
at a common whole-library effort. Each type contributes at most one, while
expansion increases its probability of discovery. Compare recorded raw-count
and richness effects to explain recovered libraries. Conditional matched-read
Hill diversity measures concentration; retain its changing eligible library
counts at every depth. Paired COVID exposure summaries additionally require
same-receptor, same-pMHC and HLA compatibility; any-target support is descriptive
and does not inherit a calibrated exposure P value from chain enrichment.

.. _cli-inventory:

A labeled reference
~~~~~~~~~~~~~~~~~~~

``vdjmatch score --reference-format labels`` reads a plain table in place of a
release archive: junctions, V and J calls, a locus column, a species column and a
``label`` or ``epitope`` column, plus the MHC fields that complete each pMHC tuple.
The rows are curated and normalised exactly as a release catalogue is, and searched
by the same scorer, so a fixed mini-database of a few targets is not a special case:

.. code-block:: sh

   vdjmatch score constructs.tsv \
     --reference assay.tsv --reference-format labels \
     --species human --locus TRB --neighborhood inverse-rank --exclude-exact \
     --output-dir assignment

This is what an assay that is its own reference needs --- a cohort queried against
itself as a fixed mini-database --- without a caller having to fabricate a release
archive to get there. Species spellings are mapped onto the catalogue's own, so a
table that says ``human`` selects its rows rather than silently selecting none.

vdjmatch cohort
---------------

A reference cohort from a release, as one flat table to feed ``vdjmatch dist`` or a
rival. The ordinary use is a **floor**: keep the peptides the release actually
supports. ``--min-records`` counts **source records** per peptide, before the
receptor key is deduplicated --- a peptide carried by one clone observed thirty times
is not thirty observations of the peptide:

.. code-block:: sh

   vdjmatch cohort --reference release.zip \
     --species human --locus TRB --min-records 30 \
     --output cohort.tsv

Limiting a peptide **from above** is a different thing, and it is off unless asked
for by name. ``--balanced-cap`` keeps at most that many distinct receptors per
peptide so that one large class cannot dominate a multi-class metric --- a
benchmark-balancing device, not an annotation-time filter, because capping a
reference discards evidence a query would otherwise have matched:

.. code-block:: sh

   vdjmatch cohort --reference release.zip \
     --species human --locus TRB --min-records 30 --balanced-cap 300 \
     --output balanced-cohort.tsv

Receptors are taken in the table's own stable key order. That order is the selection
rule: deterministic, reproducible, and independent of how the release happens to be
laid out on disk, so no seed is needed and no run can quietly draw a different sample.

Output carries ``receptor_id``, the peptide and its MHC context, the species and
locus, and a junction and V call per chain (``--locus paired`` adds the alpha pair).
``--reference-population all-valid`` reproduces the historical unfiltered population;
the default applies the shared curation.

vdjmatch dist
-------------

Receptor-to-receptor distances under the run's declared scoring rule, as a long
table to join against. ``vdjmatch search`` matches sequences; ``dist`` carries the
V genes too, so what it reports is the geometry the score is actually built on:

.. code-block:: sh

   vdjmatch dist queries.tsv --reference catalogue.tsv \
     --species human --locus TRB --radius 12 \
     --id-col clone_id --reference-id-col reference_key \
     --threads 8 --output pairs.tsv

Both inputs are TSVs naming a junction column and a V-call column; ``--locus
paired`` reads a second pair of columns for the alpha chain. Output is one row per
surviving pair --- ``query``, ``reference``, ``distance`` --- and ``--radius`` keeps
only pairs at most that far apart, with no radius keeping the whole plane. Queries
are streamed in blocks sized so one distance plane stays bounded whatever the
reference size, and each block is a single native batch.

Starting with 1.5.0, omitting ``--score-matrix`` uses VDJAM. To reproduce
a distance table generated with an explicit cost table, supply it as a
three-column ``aa.1 aa.2 cost`` file to ``--score-matrix``.

Distances are reported in the deployed unit, where one maximal substitution costs
4, **whatever table ``--score-matrix`` names**. The graded ``vdjam`` table puts a
maximal substitution at 1453 internally, so without that conversion a radius would
mean a different thing under each table; with it, the same ``--radius`` is the same
geometric statement everywhere and the tables can be compared directly.

The scoring-rule options are shared with ``vdjmatch score`` and ``vdjmatch bet``,
so a script can pin one rule and pass it unchanged to each command:
``--score-matrix``, ``--score-regions``, ``--score-position-weighting`` and
``--score-interface-weight``.

Complete subcommand inventory
-----------------------------

The sections above cover the commands an ordinary annotation or repertoire
workflow needs. The parser registers more than that, because every calculation
behind a published table is reproducible through this CLI rather than through a
private script. The commands below are the remainder: replay, calibration and
reference-diagnostic entry points. Each takes ``--help``.

Substitution tables and their units
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

``vdjmatch matrix-scale`` reports whether a substitution table is a log-odds
matrix against the junctions it will actually score, and in what units. The
junction term is a sum of residue scores, so whether that sum is *evidence*
depends on the Karlin--Altschul scale :math:`\lambda` solving
:math:`\sum_{a,b} p_a p_b e^{\lambda S(a,b)} = 1`. A positive root exists only
when some score is positive and the expected score under independence is
negative; a table that scores a random residue pair favourably on average has no
scale, and its totals are not evidence for anything.

The composition :math:`p` is read off the supplied junctions rather than assumed,
because a table published against one composition need not be a log-odds matrix
against another --- junction composition is glycine- and serine-rich and is not
the composition BLOSUM62 was published against.

.. code-block:: console

   $ vdjmatch matrix-scale --matrix mj --matrix vdjam \
       --matrix rearrangement-human-TRB \
       --junctions vdjdb.txt --junction-column cdr3 \
       --output-prefix tables

``--write-cost-table rearrangement-<species>-<locus>`` also writes that table in
the integer ``aa.1 aa.2 cost`` form ``--neighborhood-cost-table`` reads. Every
other table is already a file --- BLOSUM62 and the Miyazawa--Jernigan matrix ship
with seqtree, VDJAM with this package --- but the rearrangement table is derived
from a bundled model at call time, so without the export there is no path from
this verb's verdict to a run that uses it. Costs, not similarities: the maximum
score minus the score, on half-bit quanta, with zero on the diagonal.

``--matrix`` is repeatable and accepts ``blosum62``, ``pam250``, ``mj``,
``vdjam``, ``rearrangement-<species>-<locus>``, or a cost-table path.
A cost table has no intrinsic zero, so it is
reported in the similarity orientation it implies, which is the orientation in
which a positive expected score is the defect. ``--cys-trim`` and
``--anchor-trim`` default to the trims the junction term itself applies, so the
composition is taken over the residues actually scored.

The output column ``max_score_bits`` is :math:`\lambda S_{\max}/\ln 2`. Because
:math:`\lambda` is a scale, that product is scale-free and is the one column
comparable between tables whose entries are in different units.

Contact-defined framework regions
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The receptor is decomposed as IMGT decomposes it: CDR1, CDR2, CDR3 and
FR1--FR4. Framework residues enter the score only where measured structures put
them at an interface, which gives two named regions:

:math:`F_\mu`, the **MHC-contacting framework region**
   The framework positions the contact atlas measures against MHC. Reached by
   ``vdjmatch score-targets --target-v-regions cdr12-fmu``, which scores CDR1,
   CDR2 and :math:`F_\mu` and no CDR2.5 pseudo-loop.

:math:`F_\pi`, the **pairing framework region**
   The framework positions measured in contact with the opposite receptor chain.
   This is a set of TRA--TRB position *pairs*, not positions, so it is scored
   jointly across the two chains by the interface term and exists only on a
   paired receptor. Reached by ``--target-interface-weight``.

Neither is an IMGT region. Membership is decided by the shipped aligned-column
mapping rather than by a region label, so narrowing or dropping a loop field
moves positions into :math:`F_\mu` --- which is how IMGT position 82, the
heaviest MHC-contacting framework position in human TRA, enters the score once
the CDR2.5 window no longer covers it. Weights are Jeffreys-smoothed contact
prevalence at mean one, so each selected position counts for one scored column.

Single-chain and paired replay
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

``vdjmatch score`` replays the frozen VDJmatch receptor score from a VDJdb snapshot
and writes a run directory holding ``base.npz``, ``queries.tsv``, ``targets.tsv``,
``memberships.tsv``, ``maxima.tsv`` and ``manifest.json``. ``vdjmatch
score`` is the genuinely paired counterpart and accepts the same
contract. Both manifests record ``reduction_paths``, naming the reduction and
radius route the search actually took, so a timing can be attributed to a code
path rather than guessed from wall time.

Single-chain benchmark runs can use ``--exclude-source-exact REFERENCE_ID``.
The scorer masks a hit when the query matches its full junction and the named
source alone supports the reference key in that target. Independent support
preserves the hit. All reference keys and their frequencies stay fixed.
For these runs, ``memberships.tsv`` includes a boolean ``source_exact_maskable``
for each target and reference key, including when ``--search-targets`` limits
the output. A comparator applies the flag only on full-junction identity.
For fitted classifiers, exposure through training can persist after such a
filter. The magnitude of any resulting advantage is unknown.


For plain ``--neighborhood inverse-rank``, ``maxima.tsv`` also gives the
called winner's dimensionless ``relative_support``, :math:`R=2^{S/u}`.
Here :math:`S` is the existing ``score`` and the CLI distance unit :math:`u`
is one. A score of zero gives unit support, and a one-unit increase doubles
support. Ranking, ties and E-value calibration use the original score.
An abstention has a blank ``score`` and blank ``relative_support``.
The reference-balanced and paired-marginal variants
retain their own output schema.

To obtain support for any assayed target, select its column using
``targets.tsv`` and the query rows using ``queries.tsv``:

.. code-block:: python

   import numpy as np
   from vdjmatch.evalue import relative_support

   with np.load("run/base.npz") as scores:
       support = relative_support(scores["base"][query_rows, target_columns])

The helper accepts a scalar or an array and a finite positive ``distance_unit``.
It returns NaN for an unsupported target or when :math:`S/u` falls outside
:math:`[-1074,1024)` in float64. The TSV leaves this field blank in either
case. A finite ``score`` still gives :math:`\log_2 R=S/u` at either extreme.

Comparing targets of unequal reference count
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The inverse-rank similarity term is a negative mean distance inside the ball the
query's :math:`i`-th nearest hit defines, and the :math:`i`-th smallest of :math:`N`
draws from a background with distribution :math:`F` is expected at
:math:`F^{-1}(i/(N+1))`. A target with more reference records therefore scores higher
on that term for no reason but its size. ``--neighborhood-centring`` offers two
answers, both off by default:

``order-statistic``
   Adds back the proximity a target of that reference count is expected to yield under
   the lane's own background distance distribution, at each rank of the budget. It is a
   constant within a target, so it cannot reorder a target's own queries; what it
   changes is the comparison *between* targets.

``tail-probability``
   Replaces the term with the surprisal of the order statistic itself,
   :math:`s_i = -\log_2 I_{F(r_i)}(i,\, N-i+1)` bits, where :math:`I` is the
   regularised incomplete beta and :math:`r_i` the :math:`i`-th rank radius. This
   carries the *spread* of the size effect as well as its mean, which matters when the
   decision is a maximum over many declared targets, and it puts the similarity term in
   the same unit as the enrichment term.

The background is a sample of the lane's own reference receptors scored under the same
distance options. Its size is derived, not chosen: the deepest quantile the budget ever
reads is :math:`1/(N_{\max}+1)` for the largest declared target, and the sample is made
large enough for that quantile to rest on 1,000 observations.

Stating the prevalence of a target
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The enrichment term is a likelihood ratio: it already divides by the target's own
reference count. A search that compares targets therefore needs their prevalence stated,
and ``--target-prior catalogue-share`` states it as :math:`\log_2` of the target's share
of the declared reference records -- the ordinary Bayes prior, one bit per doubling of
the pool. It is a constant within a target, so it leaves each target's own ranking
untouched.

Without it, and with ``--neighborhood-centring standardised``, the decision is the
likelihood alone: every declared target is treated as equally likely a priori, which is
what a panel of a few comparable targets wants. With it, the decision is a posterior,
which is what an open-set search over a catalogue of thousands of unequally studied
targets wants. Which is appropriate is a property of the lane, so neither is a default.

A reference count is not a prevalence, and on a declared panel the two can point opposite
ways. Of the three MART-1-family and HCV targets in the ELAGIGILTV / LLLGIGILV /
LLWNGPMAV co-staining panel, the assay itself holds 898, 233 and 87 human TRB constructs,
while the rest of VDJdb holds 1,103, 1 and 24,689 independent keys for the same three
peptides. Taking either count for the other target's prevalence would be an error of two
orders of magnitude, so state the prior only where the reference population is genuinely
a sample of what is seen.

One-versus-many panel evidence
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

A declared panel asks *which of these targets*, not *is this a binder*.
``--panel-evidence`` adds, for every target, the evidence its reference population
gives against the pooled rest of the declared panel: the CDR3 position residues and the
V identity, each a Dirichlet(1/2) smoothed log-odds in bits, summed at unit weight
because both are already bits. CDR3 positions are indexed from both ends of the trimmed
junction, so junctions of unequal length share their conserved flanks.

Every reference record carrying the query's own junction is withdrawn from every
profile before the query is scored, at its exact multiplicity in each target. The hit
list and the profile therefore exclude the same records, and nothing else about the
reference population changes.

The statistic is one-versus-many, so it is meaningful only against a declared panel and
only for the decision of *which* target. It is measured to help where the panel's
targets are mutually confusable and their references are scarce, and to cost accuracy
where the targets are already well separated by distance and backed by large independent
reference pools. It is therefore an explicit setting and not a default, and it does not
belong in a per-target score read as a binder ranking.

``vdjmatch blast`` reports the winning label for each query of such a run, with its
E-value against a matched null source and its abstention when the evidence does not
clear the declared false-call rate.

``vdjmatch mouse-paired-rank`` ranks paired mouse queries against a fixed VDJdb
release, and ``vdjmatch paired-assay-score`` ranks one annotated paired-chain
assay group.

Neighbourhood evidence
~~~~~~~~~~~~~~~~~~~~~~

``vdjmatch evidence`` is the current neighbourhood-evidence command;
``vdjmatch evidence`` is its retained legacy name and is documented above.

``vdjmatch score-targets`` scores declared target rectangles produced by a
native comparator, for comparisons that fix the candidate set in advance.



Control preparation
~~~~~~~~~~~~~~~~~~~

``vdjmatch prepare-control`` prepares and validates explicitly stored
observed-control diagnostic models. Control preparation is computed once and
stored, and its cost sits outside the downstream rebuild budget.

Scoring with the de-novo geometry
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

``vdjmatch annotate`` scores with the deployed VDJmatch geometry unless asked
otherwise, and it resolves that geometry through the same function ``vdjmatch
score`` does, so an annotation and the benchmark lane that justified it return
the same number for the same receptors. The options below name parts of the rule
and are unset by default, so an ordinary run is the deployed one:

``--score-matrix``
   The substitution table. A contact-energy table such as ``mj`` is not a
   log-odds matrix -- its expected score under independence is positive, so it admits no
   Karlin--Altschul scale and its scores are not in bits. ``vdjam``, the
   empirical 2018 table for substitutions in same-antigen CDR3 groups, admits
   a scale on the pinned release and is the default for ``score`` and ``dist``.
   Run ``vdjmatch matrix-scale`` to
   measure the scale of any table on your own reference.

``--score-regions``
   The germline regions the score covers. ``cdr12-fmu`` is the IMGT
   decomposition with no CDR2.5 pseudo-loop: CDR1, CDR2 and :math:`F_\mu`, the
   framework positions the structural atlas measures against MHC.

``--score-position-weighting``
   Shape the junction term by the non-templated share of each position times its
   informativeness. ``auto``, the deployed setting, applies it where the
   recombination model says the locus carries a D segment and leaves it flat
   where it does not.

``--score-mhc-class``
   On ``score`` and ``dist``, restrict the measured contact weights to one MHC class, ``MHCI`` or
   ``MHCII``. The atlas does not measure one set of contacts for both: HV4, the
   fourth hypervariable region at IMGT 81--86, carries 7.49% of the human TRA
   MHC-facing contacts on class I against 2.54% on class II, while mouse TRA
   runs the other way at 2.73% against 8.50%, so the direction flips with the
   locus and a pooled weight falls between the two strata rather than
   summarising them. Unset by default, which pools them. Routing changes the
   *shape* of the V-loop block and not its scale, and on the clustering lanes it
   measured no gain worth promoting, so it is offered for lanes that are already
   stratified by class rather than recommended for an ordinary run.

The distance unit is the largest penalty between two residues that occur in a
junction, 1453 native units in VDJAM, attained by the aspartate-arginine
exchange and by every cysteine exchange under the cysteine rule. The 24-symbol
alphabet carries the IUPAC ambiguity codes and the stop so that an alignment can
read any sequence; those four symbols appear in no junction and take the same
ceiling rather than a separate fill, so the unit is always a real substitution.
``score --neighborhood inverse-rank --score-matrix vdjam --score-regions
cdr12-fmu --score-position-weighting auto`` names that same rule explicitly, for
a replay that wants it on the record. Calibrate the resulting scores against a
null scored with the same rule: a null directory built under a different one is
refused rather than applied.

``vdjmatch cluster``
--------------------

Groups a receptor population by **density** rather than by a threshold, reading the
long query/reference/distance table ``vdjmatch dist`` writes. The
distance is therefore the run's declared scoring rule, and one ``dist`` supports every
clustering below its search radius with nothing recomputed.

Connected components of a threshold graph merge two groups on a single bridging edge,
so purity collapses as the threshold grows. DBSCAN chains only through *core* points --
those with at least ``--min-points`` points within ``--eps``, the point itself included,
which is DBSCAN's own ``minPts`` -- while a border point joins a cluster without
extending it. ``--min-points 2`` asks for one neighbour and so reproduces single
linkage exactly; separation begins at three.

``--method``
   ``dbscan`` (default) or ``hdbscan``.

   ``dbscan`` cuts the cluster hierarchy at one radius. A population dense at several
   scales cannot be read that way at all: the radius that resolves the tight groups
   leaves the loose ones as noise, and the radius that reaches the loose ones merges
   the tight ones.

   ``hdbscan`` keeps whichever clusters persist longest across the whole range of radii
   instead, so no radius is chosen. It adds no parameter -- ``min_cluster_size`` is
   ``--min-points``, the count that already decides what a dense group is, and the
   transform is the ``mutual-reachability`` one above. Measured over the full search
   radius against the DBSCAN ladder at matched retention: **purity 0.6594 against
   0.5542 at retention 0.5683** on the balanced human TRB MHC class II lane (4,304
   receptors, 869 clusters) and **0.5380 against 0.2945 at retention 0.5672** on MHC
   class I (25,006 receptors, 5,197 clusters). DBSCAN stays the default and the
   preserved baseline.

   The implementation is ours rather than scikit-learn's, whose sparse precomputed path
   refuses a graph with more than one connected component -- which a receptor graph at
   any useful radius always has. It is the standard algorithm: minimum spanning forest
   over mutual reachability, condensed tree at ``min_cluster_size``, and the
   leaf-to-root stability choice. The root is never a cluster, since it holds the whole
   thresholded forest. Needs the ``diagnostics`` extra.

``--pgen-features``
   Prepared inclusive Hamming-one generation probabilities (parquet, ``junction_aa`` and
   ``pgen``). Adds an ``enrichment`` column per receptor and ``cluster_enrichment`` per
   cluster.

   DBSCAN makes a point core on a raw neighbour count, which a short generic junction
   earns for being generic rather than for having been selected. The Hamming-one
   generation probability is exactly the mass the rearrangement model puts in a
   receptor's immediate neighbourhood, so :math:`E_i = k_i / \mathrm{pgen}_i` --
   neighbours within the radius over that mass -- is observed over expected up to one
   factor shared by every receptor. Only the **ranking** is used and a ranking does not
   see that factor, which is what lets the radius stay in the scoring rule's own units
   while the expectation is a Hamming-one mass. No conversion, no fitted constant. A
   receptor with no recorded mass scores ``inf``: an absent expectation is not evidence
   against it.

   Ranking clusters by the median of their members' ``enrichment`` and keeping the top
   of that order traces a purity-retention frontier along a **selection** axis rather
   than the radius axis. Measured at matched retention on the balanced human TRB lanes:
   purity **0.5795 to 0.7514** at retention 0.166 on MHC class II, and the frontier's
   ceiling rises from 0.7259 to 0.7724 there and from 0.6395 to 0.6804 on MHC class I.

   It gates nothing on its own. An absolute cut would need the radius expressed as a
   Hamming equivalent, which the scoring rule does not supply, so the score is reported
   and the caller decides.

``--geometry``
   What the radius is measured in. Three choices, none of which adds a parameter, and
   each a transform of the edge list applied once before the curve is read, so the knee,
   the censoring check and DBSCAN itself all speak the same units.

   ``mutual-reachability`` (default)
      Each pair is raised to :math:`\max\{\operatorname{core}_k(a),
      \operatorname{core}_k(b), d(a,b)\}`, HDBSCAN's transform, where
      :math:`\operatorname{core}_k` is the point's own k-distance. Distances inside dense
      regions are left alone and those around sparse points are inflated, so a single
      radius behaves like a locally adaptive one. That is the failure mode a receptor
      catalogue has: median 4-distance spans 3.56x across the 29 human TRB MHC class II
      epitopes carrying at least 30 receptors, 8.40 to 29.88, against 1.09x across the
      three labels of the co-staining panel. ``k`` is ``minPts - 1``, the same count that
      already decides which points are core, so nothing is introduced.

      Measured at matched retention over 65 (cohort, retention) cells across 13 cohorts
      -- the twelve balanced VDJdb lanes and the co-staining panel, at retention 0.05,
      0.10, 0.15, 0.20 and 0.30 -- it gains **0.0443 adjusted Rand** on ``raw`` and wins
      **48 of the 65 cells** and 9 of the 13 cohorts, for **0.0266 purity**. Composing it
      with ``length-normalised`` adds 0.0013 adjusted Rand over it and wins fewer than
      half the cells, so the second transform is not kept.

      Because it only ever raises a distance it censors the k-distance curve sooner than
      ``raw`` does at the same search radius -- 76.3% of the co-staining panel at radius
      24 -- so build the edges wider for it, and read every geometry off one set when
      comparing, or the comparison is not matched.

   ``raw``
      The rule's own distance, unchanged. The preserved baseline: every clustering
      recorded before 10 December 2026 was read at this geometry.

   ``length-normalised``
      Each pair is divided by the mean compared junction length, so the radius is a cost
      **per residue**. Inside a search radius the pair distance barely depends on how
      long the compared junctions are -- Pearson :math:`r` of +0.0903 on the three-pMHC
      co-staining panel and +0.0363 on the balanced VDJdb human TRB MHC class II lane,
      over equal-length pairs -- but a point's k-distance depends on it strongly, +0.4398
      and +0.3047, and on the panel the median 4-distance runs from 25.41 at junction
      length 13 to 37.20 at length 17, a rise of 1.71 units per residue. Long junctions
      are not scored on a larger scale; they are **sparser**, because their sequence
      space is larger and the catalogue samples it no more deeply, so one global radius
      is a strictly harder criterion for them. Dividing by the mean compared length drops
      that correlation to -0.1478 and -0.0281. It is the same move that makes sequence
      identity a fraction rather than a count. A paired receptor counts both junctions,
      because both are scored; name the second column with ``--alpha-junction-col``.

``--eps``
   The radius, in the rule's distance units -- or in the geometry's, when one is chosen:
   per residue under ``length-normalised``, and in raised distance under
   ``mutual-reachability``. ``--search-radius`` is converted to the same units before it
   is enforced, so an ``--eps`` that could read a truncated neighbourhood is still
   refused. Omit it and the radius is the Kneedle knee
   of the k-distance curve: sort each point's distance to its k-th nearest neighbour
   ascending, normalise both axes to the unit square, and take the point lying furthest
   below the chord from first to last, which is where a convex increasing curve turns
   upward. ``minPts`` counts the point itself, so the distance read is that of the
   ``minPts - 1``-th *other* neighbour; asking the curve for ``minPts`` instead reads one
   neighbour too far out and selects a radius that is systematically too large.

``--eps-factor``
   The knee is scaled by this fraction before use, because the raw knee sits above the
   density scale that separates antigens. On the mouse TRB catalogue (4,435 receptors,
   28 epitopes) the raw knee lands at 12.1 to 15.4 weighted units, where one component
   already holds 1,361 to 3,684 receptors and modal-epitope purity has fallen to 0.098
   to 0.341; the separating region is 4 to 8 units at purity 0.65 to 0.91. The default
   is the value ``mir.bench.metrics.cluster`` records for the same correction on a PCA
   embedding of a different receptor representation -- adopted from that owning
   implementation rather than fitted here. Scaled, the selected radius is 4.84, 5.52 and
   6.16 units at ``--min-points`` 3, 4 and 6, giving purity 0.865, 0.857 and 0.838 at
   retention 0.313, 0.299 and 0.255: one stable operating region rather than three
   different answers. Ignored when ``--eps`` is given.

A knee that lands on the curve's own floor is refused: it has the minimum for its value,
so the curve has not turned by it, and taking it would set the radius to the floor and
reduce DBSCAN to exact matching while reporting a selected radius. Measured, this happens
where the curve has no convex turn inside the search — human TRA MHC class II has a
k-distance median of 14.5 weighted units against a search radius of 24 and lands on the
floor, while human TRA MHC class I on the same search has median 9.6 and a knee. Duplicate
junctions are *not* the cause: 4.1% of the class II curve sits at the floor against 5.8%
of the class I curve that works.

``--max-censored``
   A k-distance curve read from an edge table built at too small a search radius is cut
   off before it turns, and a knee taken from it reflects where the search stopped
   rather than the population. When more than this share of the population has no k-th
   neighbour inside the search radius, the knee is refused and the command says so.
   Rebuild the edges at a larger ``dist --radius``, or pass ``--eps`` explicitly.

Ties at the boundary are kept throughout: a neighbour exactly at ``--eps`` counts, and
two points at equal distance are never separated.

``vdjmatch evalue``
-------------------

Reports the Karlin-Altschul tail per query, and the check that it is calibrated. With
:math:`N` distinct keys in the target population and :math:`M` in the declared control, a
query with :math:`n_{\text{control}}` control neighbours inside the search ball is
expected to have

.. math:: E = \frac{N}{M}\, n_{\text{control}}

target neighbours by the background process alone; anything above that is the
antigen-driven convergence the annotation reads. The claim needs no labels to test, so
the verb writes both the predicted ``E`` and the observed ``n_target`` for every query
and reports their agreement.

Measured on 20,000 human TRB queries against the MHC class I catalogue
(:math:`N` = 22,843 distinct junctions) with the pinned ISALGO AIRR Control human TRB
lane as background (:math:`M` = 906,792 distinct junctions, seed 20260722), exact hits
punctured on both sides:

.. list-table::
   :header-rows: 1

   * - radius
     - queries with a target hit
     - median E
     - max ``n_target``
     - Spearman
     - Pearson (log1p)
   * - 1
     - 6,024 of 20,000
     - 0.0756
     - 33
     - 0.5169
     - 0.6851
   * - 2
     - 13,130 of 20,000
     - 1.184
     - 220
     - 0.8574
     - 0.8912
   * - 3
     - 17,561 of 20,000
     - 18.39
     - 988
     - 0.9447
     - 0.9429

The agreement covers **every** query, not only those with a hit: a query the background
predicts few neighbours for and which then has none is the prediction coming true at the
low end, and dropping it would keep only the cases the formalism finds easiest.

``--radius``
   Search radius in edits. The budget is built by
   :func:`vdjmatch.match.scope.graded_search_params`, which owns that construction --
   a hand-built ``SearchParams`` leaves the per-operation edit limits at zero and returns
   no hits at any penalty.

``--exclude-exact``
   Punctures distance-0 hits on both sides. This is a hit-list filter only: no key leaves
   either population, so :math:`N` and :math:`M` are unchanged.

Query rows are the caller's: one output row per input row, in input order, duplicates
kept. Only the two reference populations collapse to distinct keys, because :math:`N` and
:math:`M` are key counts.

This is not ``vdjmatch blast``. ``blast`` calibrates the complete open-set decision --
target selection, acceptance cutoff and abstention -- against a background replayed
through the whole scorer, and takes two score directories to do it. ``evalue`` reports
the per-query tail the formalism predicts, from three sequence columns.


Declaring a background
~~~~~~~~~~~~~~~~~~~~~~

``vdjmatch background`` writes the query table a calibration run needs, from one
of the two declared backgrounds, with a receipt that says which.

The first is drawn: ancestral sampling over the rearrangement model's Bayes net,
through :func:`vdjtools.model.generate`, which is the same model whose marginals
the generation probability reads off. These are real rearrangements carrying no
specificity, which is exactly what a false-call rate has to be measured on. The
seed is required rather than defaulted --- a background nobody can redraw is not
a declared input --- and the receipt records the model's file digests beside it.

The second is observed: ``--from-control`` reads a control repertoire through
:func:`vdjmatch.evalue.mock_reference.control_events`, the module that already
owns turning raw control rows into junction/V/J events. Read abundance is not
carried: the gate counts receptors the rule was asked about, and a clonotype
seen a thousand times is still one receptor to search. Omitting ``-n`` declares
the whole repertoire; giving it subsamples, with the seed.

Either way a paired background is an independent draw per chain, paired at
random. That is the whole of the pairing, and it is deliberate: a modelled
pairing would put structure into the population the gate exists to measure
against, and the two control files were never observed together either.

.. code-block:: console

   $ vdjmatch background --species human --locus TRB -n 100000 --seed 20261204 \
       --output-dir null/generated-human-TRB
   $ vdjmatch background --species human --locus TRB --seed 20260722 \
       --from-control HomoSapiens.TRB.txt.gz \
       --output-dir null/control-human-TRB

Each directory holds ``queries.tsv``, which ``vdjmatch score --null-source``
takes, and ``manifest.json``. The two backgrounds are reported separately and
never pooled: they answer the same question about different populations.
