The VDJmatch annotation score
=============================

Ordinary annotation uses a fixed receptor catalogue. The selection table
identifies the score as ``vdjmatch``. Rebuild calibration banks when the
scorer or reference changes, even when the score name stays the same.
A query :math:`q` represents TRA, TRB or a genuine
TRA–TRB pair. A target :math:`e` comprises the peptide, its recorded MHC
restriction and its MHC class. Each chain contributes its anchor-inclusive
amino-acid junction and mapped V allele. Distinct search keys can carry
multiple source observations. A paired-chain key records two chains observed
in the same reference receptor.

The default :ref:`inverse-rank score <inverse-rank-score>` combines weighted
receptor distance with enrichment across successive target neighbourhoods.
Each ranked radius includes all tied keys in the target and in the compatible
other-peptide pool. Single and paired receptors use the same reducer. A paired
distance compares both chains to the same linked receptor. The historical
competitive score and the separately evaluated motif, structural and
neighbourhood variants are retained below for interpreting archived results.

Benchmark provenance
--------------------

The measured NLV and ELA–LLW–LLL experiments are separate query
cohorts. TCRvdb was compiled without those two experimental series.
An NLV- or LLW-labelled target in TCRvdb denotes a target in that
cohort. VDJdb is the reference catalogue and may contain records
from the separate experiments. Cohort provenance and exposure to the
reference or a rival's training data are separate checks. Benchmark
exact-hit exclusion masks hits and leaves the reference model fixed.

Receptor distance
-----------------

Residues are compared by a substitution cost table. Since version 1.5.0,
``score`` and ``dist`` default to ``vdjam``, the empirical 2018 log-odds
table. It compares observed and expected substitutions in same-antigen
CDR3 groups, weighting sites by their probability of non-templated origin.
Its expected score on the pinned release is negative, so a Karlin--Altschul scale
exists at :math:`\lambda=0.002139` for the raw integer similarity scores.
The assay alignment uses the nonnegative substitution costs derived from that table. ``vdjmatch matrix-scale``
reports the scale of any table.

The source-precision static geometry in the development version computes
:math:`100(S_{aa}+S_{bb}-2S_{ab})` directly from the original similarities
in binary64. Native ``dist`` and ``score`` use these costs for each junction
position. Aligned V regions use the BLOSUM62 conversion below. Native VDJAM scoring projects an origin- and
context-specific loss at each endpoint using the bundled AIRR Control counts. The tagged 1.5.2 release rounds
similarities to integer centi-units before forming substitution costs.
Its exact wheel reproduces the published static baseline.

The gap scale is the largest
substitution penalty in the table, :math:`G=1453.2629253072748` native
units between two real residues (every cysteine exchange, under the
cysteine rule). The neighbourhood reducer and ``dist`` report deployed
units. The default ``annotate``, ``score`` and ``dist`` paths use the
source-precision geometry and float64 endpoint kernel. The historical 1.5.2
release rounds similarities to integer centi-units. The neighbourhood score
records its exact geometry and producer in the calibration manifest.

The live junction distance uses N-terminal trim three and C-terminal trim two.
The retained nearest-reference helper, stem4/kernel and reference-rule paths
also have a symmetric three-residue trim used by their own recorded producers.

The current codon-derived alternative, ``rearrangement-<species>-<locus>``,
uses the locus-specific insertion model described in :doc:`scoring`. The
historical retrieval comparison used a different, single-codon-step table.
For that comparator and distinct
residues :math:`a,b`, let :math:`n_a,n_b` count
their synonymous codons and :math:`e_{ab}` count codon pairs that differ at
one base and encode the two residues. Each codon has nine possible base
changes, including those leading to a stop. The similarity is the average
of the two directional probabilities,
:math:`s_{ab}=\tfrac12[e_{ab}/(9n_a)+e_{ab}/(9n_b)]`. The cost of a
mismatch is :math:`\max_{x\ne y}s_{xy}-s_{ab}=2/9-s_{ab}`, with the
identity cost fixed to zero. Thus 115 of the 190 distinct unordered residue pairs have
zero one-step probability and share the maximum mismatch cost of 2/9.
The released ``vdjam`` table gives a distinct penalty for most of the
same 190 pairs. For example, D/E costs zero in the retrieval comparison
and about 326 native penalty units in ``vdjam``.
The original implementations are available in the
`legacy VDJAM resource <https://github.com/antigenomics/vdjmatch/blob/f42fc54d15f2e27439ad6981d086cdf8de629408/src/main/resources/vdjam.txt>`_
and the `codon-step comparator <https://github.com/antigenomics/vdjmatch/blob/2299423eb52a5a873843e06566f082edb9684f0b/bench/loo_vdjam.py>`_.

The capped construction below is the published comparator's own distance
definition, recorded here so its geometry can be stated exactly. It is not a
setting of ours. It admits **no** Karlin--Altschul scale: its expected score is
:math:`+0.452574`, strictly positive, so no positive root exists, and it pins 494
of the 552 ordered off-diagonal pairs to a single cost, leaving five distinct
values in the whole table. Those ties enter at the bottom of the score and
propagate into distances, ranks and the final call.

For it, let :math:`B(a,b)` be the BLOSUM62 substitution score and
:math:`B^\star=\max_{a\neq b} B(a,b)=4` its largest off-diagonal value.
The native comparison charges zero for identical residues. For distinct
canonical residues it charges

.. math::

   \delta(a,b)=\min\{B^\star,\,[B^\star-B(a,b)]_+\},\qquad [x]_+=\max(0,x),

the shortfall of a substitution against the most conservative one, floored at zero and
capped at :math:`B^\star`. The cap binds for 338 of the 380 off-diagonal pairs, so most
distinct residue pairs cost the same. :math:`B^\star` is also the unweighted cost of one gap
residue. The sum discards three
junction residues at the N terminus and two at the C terminus from the
substitution sum. For junctions of different lengths, the native alignment
places one contiguous gap block and charges four units per gap residue.
With the junction weight :math:`w_J=3`, one maximal core substitution and one gap residue
both cost :math:`w_J B^\star=12` native distance units.
Let :math:`d=|\ell_q-\ell_r|` be the length difference of the full
junctions, with lengths :math:`\ell_q` and :math:`\ell_r`, and
:math:`\Pi(q,r)` the permitted alignments of their retained residues.
VDJmatch shares the comparator’s gap placement rule. Its substitution
penalties and position weights differ. At equal lengths there is one
ungapped alignment. For unequal lengths, the block spans the whole
length difference. Let :math:`s` be the shorter full junction length
and :math:`j` the number of its residues before the gap.
The legal placements are built, not solved for. Start from the rule that the block begins
at least five residues from either end of the shorter junction, :math:`[5,\,s-5]`. Where
that interval is empty — a junction too short to keep five residues on both sides — widen
it symmetrically until it is not, which gives :math:`[h,\,s-h]` with
:math:`h=\min\{5,\lfloor s/2\rfloor\}`. Then restrict it to the trimmed core and its two
ends, :math:`[3,\,s-2]`. The surviving boundaries are

.. math::

   \max(3,h)\;\leq\; j \;\leq\; \min(s-2,\,s-h).

For example, :math:`s=13` gives four placements, after residues 5
through 8. At the minimum supported frozen length :math:`s=5`,
the trimmed core is empty and only boundary 3 is legal. Changing the placement window
changes which boundaries are eligible, and so changes the observable set; the closed form
above is a consequence of the construction, not a definition of it.
A 3-N/3-C research variant trims one more C-terminal residue.

The native comparator also allows a fixed position for the single gap and permits
custom metrics including Smith–Waterman local alignment. The
native-default comparator uses the movable gap. The VDJmatch local and
global alignment experiments are separate diagnostics, not options to weigh
against that default.
See the `native methods chapter <https://pmc.ncbi.nlm.nih.gov/articles/PMC9719034/>`_
and :download:`comparison provenance notebook <../bench/comparisons/comparison-provenance.ipynb>`. The current :ref:`inverse-rank score <inverse-rank-score>` uses VDJAM for
junctions. In native units :math:`D_J` charges :math:`G` per gap residue,
where :math:`G` is the table's largest substitution penalty. For aligned
positions, average the two context-adjusted endpoint penalties and multiply
by the larger positional weight. Minimize the sum over legal placements.

With ``--score-position-weighting auto``, TRA uses unit weights. TRB uses
positional informativeness. Human TRB also accounts for the non-templated
share estimated from V retention using the first allele of each gene.
Mouse TRB does not borrow human retention estimates. Core weights are
normalized to mean one before applying a floor of 0.01.

Templated V positions use aligned BLOSUM62 penalties. Multiply
:math:`B(a,a)+B(b,b)-2B(a,b)` by :math:`G/26` to put the largest
canonical exchange on the same scale as a junction gap. A column with a
missing or noncanonical residue contributes zero.

The shipped default region set is ``cdr12-fmu``, the IMGT decomposition with no
CDR2.5 pseudo-loop:

.. math::

   D = \frac{4}{G}\left(3 D_J + D_{\rm CDR1} + D_{\rm CDR2} + D_{F_\mu}\right).

:math:`F_\mu` is the set of framework positions the contact atlas measures in
contact with MHC in at least ten structures. For contact count :math:`n_p`
at position :math:`p`, normalize :math:`n_p+1/2` to mean one over the block. This
preserves the total weight while changing its distribution. Dropping
the CDR2.5 pseudo-loop moves IMGT 81--86 out of the loop columns and into
:math:`F_\mu`, where the atlas records the heaviest human TRA MHC contact
(position 82) as having been all along. Framework positions therefore enter the
score **by measurement, not by assumption** -- the point of the term.

The weights are resolved per locus, because the two chains face the ligand
differently, and the scale factor that preserves the block mass is read off the
whole locus once, so every later call on any subset of alleles charges the same
distance for the same pair of receptors.

Historical frozen geometry (1.3.0--1.4)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The geometry frozen at 1.3.0, retained for reproducing published rows, used CDR1,
CDR2 and the short FR3 segment historically indexed as CDR2.5. Its native
distance is :math:`D_0=3D_J+D_1+D_2+D_{\rm FR3}` and its per-chain geometry

.. math::

   D_w = 3D_J + D_1 + \frac34 D_2 + \frac32 D_{\rm FR3}
             + \frac{D_1+D_2+D_{\rm FR3}}{256}.

The implementation started from :math:`D_0` and added the three loop weight
corrections in the frozen binary64 order. The simpler base weights
:math:`(1,3/4,3/2)` lowered 23 of the 72 frozen ranking endpoints on the matched
comparison, which is what those four constants encode. They are replaced above by
one measured contact table; selecting ``--score-regions cdr12plus`` restores the
CDR2.5 block.

Evidence scores, dissimilarities and metrics
--------------------------------------------

The historical competitive score :math:`S(q,e)` ranks a query against a fixed
peptide–MHC catalogue. It depends on other receptors and their labels,
so it is evidence rather than a distance between two receptors.
The underlying weighted pairwise geometry :math:`D_w` is nonnegative,
symmetric, and zero for identical resolved keys. It fails two metric axioms.

* Different full junctions can have zero dissimilarity when they differ
  only in the trimmed residues and use the same V allele.
* The triangle inequality can fail even with the same V allele. The
  frozen implementation gives distances 12, 12 and 72 for the
  consecutive pairs and endpoints of
  ``CASAAAACACACAAAFF``, ``CASAAAACACACAAAAFF`` and
  ``CASAAACACACAAAAFF``. Each adjacent pair aligns with one gap.
  The two endpoints have equal length and use substitutions.
  The residue table itself also violates the inequality:
  :math:`\delta(F,H)=4>\delta(F,Y)+\delta(Y,H)=1+2`.

When zero must identify a full receptor key, a simple companion
dissimilarity is :math:`D_w(q,r)+\mathbf{1}\{\operatorname{key}(q)\ne
\operatorname{key}(r)\}`. For example, define the key by the full
junction and resolved V allele on each chain. The extra unit preserves
relative order among nonidentical keys. The triangle counterexample
still gives :math:`73>13+13`.

Exact and Hamming neighborhoods use full junction identities. Hamming
distance is a metric within an equal-length stratum. For unequal lengths,
global Levenshtein distance on complete junctions is a metric because
any two edit paths can be concatenated. A weighted counterpart can
retain the canonical residue preferences using shortest-path closure
of the substitution table and unrestricted global edits. On the 20
canonical residues the closure changes only the symmetric F–H entry
from four to three. For an identity defined by junction and resolved V
allele, add a positive cost for different V alleles. Summing these
chain metrics with positive weights gives a metric on complete pairs
with fixed chain roles. Any additional fields that define identity must
also receive a positive cost when they differ. This metric construction
is separate from the frozen VDJmatch ranking and calibration.

An exhaustive radius or k-nearest-neighbor search can use the frozen
dissimilarity directly. A search that prunes by the triangle inequality
requires a metric or a separately proven bound. Ward linkage additionally
requires Euclidean geometry.

The frozen geometry minimizes a sum of substitution and gap costs.
The VDJAM substitution cost :math:`\delta` is defined above. A native
kernel that accepts similarities can represent this cost as
:math:`s(a,b)=-\delta(a,b)`. Its diagonal is zero, so the kernel's
conversion :math:`s(a,a)+s(b,b)-2s(a,b)` yields :math:`2\delta(a,b)`.
The frozen junction code divides out that factor before applying the
junction weight of three. Gap costs must follow the same unit conversion.
Unconstrained local alignment on nonpositive similarities can always
choose the empty alignment at score zero. Use raw similarities for the
local arm, or require residue coverage in a cost-minimizing alignment.

The experimental Smith–Waterman and Needleman–Wunsch arms instead
align using raw BLOSUM62 similarities and affine gap penalties. Let
:math:`H(x,y)` be the resulting optimal similarity for a segment,
using the same mode and penalties for self-alignment and cross-alignment.
Convert it once to distance units through

.. math::

   D_H(x,y)=\frac{H(x,x)+H(y,y)-2H(x,y)}{2}.

The native alignment replay returns the numerator. The two self-scores
set the similarity scale for the two sequences. For a fixed query and
reference, they are constant across candidate alignments. Therefore
maximizing :math:`H(x,y)` minimizes :math:`D_H(x,y)` for that pair.
Applying a residue cost before alignment defines a different
objective and can select different alignments. Local and global modes also
optimize different alignment sets. Treat the resulting distance as a
dissimilarity unless its metric properties are established for the
chosen mode. Apply segment weights after the conversion to distance.
Align each contiguous framework segment independently. An isolated
TRA–TRB contact joins positions on two chains and is evaluated as a
pair of sites under the interface term. It does not define a continuous
sequence segment for alignment.

The human FR3 research candidate blends two costs for the same short
germline segment. With :math:`w_{\rm FR3}=3/2+1/256` and
:math:`\eta=1/512`, replace this segment's contribution by

.. math::

   w_{\rm FR3}\bigl[(1-\eta)D_{\rm FR3}+\eta D_{\rm SW}\bigr].

Here :math:`D_{\rm SW}` uses the self-normalized Smith–Waterman
dissimilarity above with raw BLOSUM62 and gap opening and extension
parameters both set to two. The compiled correction uses the equivalent
residual :math:`\eta w_{\rm FR3}(D_{\rm SW}-D_{\rm FR3})` for each chain.
The replacement covers the existing FR3 segment only. CDR1, CDR2,
the 3-N/2-C trimmed one-gap junction score, and any separately
configured paired interface term retain their baseline definitions.
The same native fallback applies when the frozen correction is
unavailable. Full-junction global and local alternatives and the
separate 3-N/4-C flank split caused regressions in the organizer
replay.

The fraction :math:`1/512` was selected by matched benchmark replay.
At :math:`1/256` the local variant lowered two paired fixed-reference
human endpoints. The smaller local fraction improved five organizer
and four fixed-reference endpoints with zero losses, keeping all six
measured NLV endpoints and all three LLL–LLW–ELA correct counts.
This is an explicit human research component. Whole-search
calibration and broader verification remain pending.

Substitution matrix choice
~~~~~~~~~~~~~~~~~~~~~~~~~~

With the same target keys, exact-hit mask, loop weights and reducer,
the matched matrix replay replaced only the target distance. For
the unclipped BLOSUM62 arm, the residue cost was
:math:`B(a,a)+B(b,b)-2B(a,b)`. Each alternative distance was scaled
so that its largest substitution cost was four. The native
other-peptide comparison stayed clipped. This is a comparison of
costs in the same single-gap geometry. The Smith–Waterman FR3
comparison above uses a separate alignment objective.

Clipped costs beat the native comparator on all 78 matched human ranking
endpoints, compared with 65 for VDJAM, 63 for unclipped BLOSUM62, 53
for PAM250 and 47 for MJ. In a direct comparison on those 78
endpoints, clipped won 33, tied 2 and lost 43 against unclipped
BLOSUM62. The unclipped arm lowered 30 of the 72 fixed-reference human endpoints
relative to frozen VDJmatch and lowered measured NLV TRB average precision
by 0.02108. The archived replay retained clipped costs under its
nonregression criterion. The current scorer uses the empirical VDJAM table for junctions.

In the historical competitive reducer, for target key :math:`r`, order hits by
:math:`d(q,r;e)=D_w(q,r)-a\log_2\max(1,n_{er})`, where :math:`n_{er}` counts
distinct reference IDs supporting that target key. Only TRB uses a nonzero
:math:`a`, a discount of :math:`9/32` units per doubling of support. The
discount is zero for zero or one source ID. Its logarithm gives each
doubling the same effect. A reference ID identifies recorded support.
The archived benchmark takes the maximum distinct-ID count among
compatible raw keys mapping to a native key. Its annotation and
generated null counted distinct IDs across compatible rows for a native
key. Its fixed-target replay used the native distance where the loop
correction was unavailable.

When both chain corrections are available, for a pair :math:`q=(q_\alpha,q_\beta)` and a paired-chain key
:math:`r=(r_\alpha,r_\beta)`, use

.. math::

   d(q,r;e)=D_w(q_\alpha,r_\alpha)+D_w(q_\beta,r_\beta).

Order these joint distances across paired-chain keys for the same target. Compute
the native competitor distances by summing the two native distances to each
paired-chain competitor. A missing correction on either chain leaves the native
pair distance in the replay. Apply the pair margin and gap adjustment once, after
ordering. For example, two paired-chain keys with chain distances :math:`(2,14)`
and :math:`(9,3)` give joint hit distances 12 and 16. Taking the minimum of
each chain separately would give 5, a distance to neither paired-chain key.


Let :math:`d_1\le d_2` be the two smallest finite target hit distances,
including equal distances from distinct keys. If only one hit is finite,
repeat :math:`d_1`.
Let :math:`c` be the :math:`k`-th smallest **native** distance in the pooled
background of other-peptide keys with compatible MHC-A, MHC-B and
MHC class. Count each distinct key in that union once. Use the last position if the
fixed background has fewer than :math:`k` keys, and :math:`+\infty` for an
empty background. Under benchmark exact exclusion, read masked hit distances
as :math:`+\infty` without changing model counts or rank positions. The exact
mask compares anchored junctions, requiring equality on both chains for a
pair, and applies to target and background hits. The generated-null run
retains exact hits.

For peptide-withheld evaluation, remove each held-out peptide at every
restriction before building the catalogue for that fold. Each retained
target keeps its original target keys. Its competing background uses
the remaining compatible other-peptide memberships, so a physical key
with another retained compatible label can still supply a competitor.
The paired background rank is one. Withholding competitors can
therefore only increase :math:`c` for a retained target and can only
raise its competitive score. Recompute the query winner and its ties
over the retained targets. Keep this withheld-source call rate separate
from the generated-bank rate.

Let :math:`L` count observed chains and let :math:`C=3\cdot4=12`
be the maximum weighted junction cost of a single substitution or
gap residue. Limit the total difference between the first and second
hit distances to :math:`4LC`, the same cost as four maximum-cost
junction edits per observed chain. This sets the scale of the cap
and allows the hit distances to include loop costs. The midpoint cap
is :math:`g_\star=2LC`. The archived competitive score was

.. math::

   \begin{aligned}
   X &= [d_1+Lm-c]_+,\\
   G &= \min\{g_\star,[(d_1+d_2)/2-d_1]_+\},\\
   S(q,e) &= -d_1-\gamma X+bG.
   \end{aligned}

The leading term :math:`-d_1` rewards the best hit. The per-chain margin
:math:`m` sets its desired lead over the background, and :math:`\gamma`
sets the cost of falling short. The order :math:`k` sets the background
comparison rank. The gap weight :math:`b` penalizes separation for TRA and
paired-chain receptors and rewards it slightly for TRB. All distance terms have native
distance units. The weights :math:`\gamma,b` are dimensionless.
The VDJAM entries are scaled substitution log odds. Those
costs, the reference competition and the second-hit term
define an evidence score in distance units without a likelihood-ratio
interpretation. Displaying :math:`-S` as a lower-is-better evidence cost
reverses the cutoff inequality. Its zero does not identify a receptor,
and TRB source and gap terms can make that cost negative.

The gap contribution is in :math:`[-2.4,0]` for TRA, :math:`[0,0.15]` for
TRB and :math:`[-4.8,0]` for paired-chain receptors. An equal-length
junction of length :math:`\ell` can contribute up to
:math:`12[\ell-5]_+` before V-loop terms, and other terms or unequal lengths
change the range further. In the matched fixed-reference human ranking queries
(2,636 records per axis), median full junction lengths were 13 for TRA
and 14 for TRB. Their median core lengths of eight and nine give loose
substitution-only midpoint scales of 48 and 54 units. A tested length-based
cap used :math:`g_\star(q)=6\sum_i[\ell_i-5]_+`. Here :math:`\ell_i`
is the full junction length of observed chain :math:`i`. Neither this
capacity nor the cost matrix determines how far apart the two best
reference hits are in a real panel. The original support-gap sweep fixed the
cap across its variants.
Its value remains a design choice. In the matched ranking replay,
the midpoint gap exceeded the frozen cap in 69 of 8,295 finite
query–target scores across fixed-reference human and measured NLV. Halving the cap
changed 374 scores and lowered 32 of 78 endpoints.
Doubling it or using the query-core capacity each changed 69 scores and
lowered six endpoints. All cap options beat the native comparator on the 78
endpoints. The frozen cap also preserved all frozen VDJmatch endpoints.
In real arithmetic :math:`G=\min\{d_2-d_1,4LC\}/2`.
Binary64 evaluation forms the midpoint before subtracting :math:`d_1`
to preserve the frozen scores.

An infinite :math:`c` gives :math:`X=0`, and a target with no finite hit has
:math:`S=-\infty`. A target with one finite hit and an infinite competitor
distance gives :math:`S=-d_1`. For TRA and pairs, the nonnegative distance
and two penalties imply :math:`S\leq 0`. For TRB, the source discount
can make :math:`d_1` negative. The nonnegative competitor penalty and capped midpoint
gap give the exact all-target search bound
:math:`S\le -d_1+g_\star\max(b,0)`. A target can be skipped once its bound
is strictly below the best score already found. Equality still needs to
be checked for an exact tie. The settings below are the frozen choices
from the matched tuning study.

.. list-table::
   :header-rows: 1

   * - Receptor
     - :math:`k`
     - :math:`\gamma`
     - :math:`m`
     - :math:`b`
     - :math:`a`
   * - TRA
     - 8
     - :math:`1/10`
     - 12
     - :math:`-1/10`
     - 0
   * - TRB
     - 1
     - :math:`1/4`
     - :math:`17/4`
     - :math:`1/160`
     - :math:`9/32`
   * - Paired-chain
     - 1
     - :math:`1/40`
     - 6
     - :math:`-1/10`
     - 0

The TRA margin is one maximum-cost junction edit per chain
(:math:`m=C`). For pairs it is half that cost per chain
(:math:`m=C/2`), so the two settings have the same total margin
:math:`Lm=12`. The TRB margin :math:`17/4`, the background ranks,
and the penalty and support weights are empirical settings.
A unit of margin shortfall costs :math:`\gamma` score units. A unit
of midpoint gap below the cap changes the score by :math:`b` units.
These interpretations do not require fitting a new parameter.

The common :math:`1/256` increment on the three V-loop weights is empirical.

Historical single-chain competitive scores
------------------------------------------

Set :math:`g=\min(24,[(d_1+d_2)/2-d_1]_+)` for the two ordered hits
from one chain. Use the target-hit distances for the appropriate locus
and the native competitor distance :math:`c_k` at order :math:`k`.
Then

.. math::

   \begin{aligned}
   S_{\mathrm{TRA}} &= -d_1-\tfrac1{10}[d_1+12-c_8]_+-\tfrac1{10}g,\\
   S_{\mathrm{TRB}} &= -d_1-\tfrac14[d_1+\tfrac{17}{4}-c_1]_++\tfrac1{160}g.
   \end{aligned}

The TRB support discount is already included in the ordered hit distances.
For example, if a TRB target has only one hit, the repeated distance gives
zero gap contribution. With an empty competitor panel, its score is
then simply :math:`-d_1`.

Paired-chain score and neighborhood decisions
------------------------------------------------

For a genuine paired-chain reference, first add the two chain distances.
In the historical competitive reducer, let :math:`d_1,d_2` be the first two ordered distances to the same target
and :math:`c_1` the nearest compatible native other-peptide distance.
The paired score applies the competitive terms once to those joint
distances:

.. math::

   S_{\alpha\beta}=-d_1-\frac{[d_1+12-c_1]_+}{40}
     -\frac{\min\{48,[(d_1+d_2)/2-d_1]_+\}}{10}.

The margin 12 is twice the selected six units per chain. The cap 48
is twice the single-chain cap. Separate best hits on the two chains
cannot supply :math:`d_1`.

On the paired organizer panel, the VDJmatch replay evaluates within-target
neighborhood density.
For a group of :math:`n` constructs, mask the query itself and any
additional exact paired-junction hits specified by the protocol. Order
the remaining distances :math:`d_{(1)}\leq\cdots\leq d_{(k)}` and use

.. math::

   S_{\text{assay}}=-\frac{\sum_{j=1}^k (k-j+1)^{7/3}d_{(j)}}
                              {\sum_{j=1}^k(k-j+1)^{7/3}},\qquad
   k=\max\{1,\lfloor 31(n-1)/250\rfloor\}.

The decreasing rank weights emphasize the closest neighbors. The
weights are normalized to sum to one. For rank exponent
:math:`p`, their real-arithmetic form is proportional to
:math:`\exp\{p\log[(k-j+1)/k]\}`. At :math:`p=0` the
score is the negative mean of the first :math:`k` distances, and as
:math:`p\to\infty` it approaches the negative nearest distance
for a supported row. At :math:`k=1` it is the negative nearest
distance for any exponent. The replay retains the original power and
reduction order in binary64.

The VDJmatch replay selected the fraction and exponent on the supplied
organizer panel. All eight observed
neighbor counts stay fixed for fractions in
:math:`[15/121,16/129)`. The endpoints have cross-product difference
one, so their mediant :math:`31/250` has the smallest denominator among
fractions strictly between them. It equals 12.4%. One eighth would add
one neighbor in four groups. At the selected width, a square rank
weight lost four organizer endpoints and lowered 18 relative to
the selected exponent. If fewer than :math:`k` distances are
finite, the case is unscored. Rounding the exponent to 2.33
retained the organizer wins but lowered two accepted assay-local
endpoints. Equal distances
at the boundary have equal effect on this distance average. This score
operates within an already specified target group.

For cross-target classification, a count-based neighborhood can instead
use the same receptor distances with a radius :math:`r`. For the finite
eligible reference set :math:`H(q)` and the labels :math:`L(h)` of reference
key :math:`h`, define

.. math::

   V_e(q;r)=\sum_{h\in H(q)}
     \mathbf{1}\{D(q,h)\leq r\}\mathbf{1}\{e\in L(h)\}.

One fixed-radius rule chooses a unique maximum positive vote, subject to
a declared minimum support. A kNN version sets :math:`r` to the
:math:`k`-th finite distance, using the last distance if fewer than
:math:`k` eligible hits exist. It includes all ties at the boundary.
Count each distinct physical key once per supported label and
abstain for no eligible hit, insufficient support, or tied target votes.
This is a classification rule for evaluation. The accepted organizer
density score and the fixed-reference evidence score above retain
their respective definitions and cutoff scopes.

Epitope enrichment across a reference catalogue
------------------------------------------------

In the fixed-reference VDJmatch score, :math:`d_1,d_2` are taken separately
for each candidate pMHC. A nearer key for a different peptide can
influence the background comparison, and another candidate can win.
For a cross-target neighborhood, count each distinct physical key
once. If it supports several pMHC labels, count it once for each
supported label while keeping one key in the neighborhood denominator.

Let :math:`N` be the size of the fixed catalogue, :math:`N_e` the
number of keys supporting target :math:`e`, :math:`m` the number
of finite neighbors including ties, and :math:`x_e` the number of
those neighbors supporting :math:`e`. The local fraction, background
fraction and observed enrichment ratio are

.. math::

   f_e=x_e/m,\qquad \pi_e=N_e/N,\qquad R_e=f_e/\pi_e.

Apply this rule to represented targets with :math:`N_e>0`. With
:math:`m=0` the local fraction and enrichment are undefined, so the
rule abstains. At :math:`m=N`, every represented target has
:math:`x_e=N_e` and :math:`R_e=1`.

For a neighborhood defined by distance alone, a finite-catalogue
reference model draws :math:`m` keys without replacement under
exchangeable target membership. Rank target support using the upper
hypergeometric tail

.. math::

   p_e = \Pr\{X_e\geq x_e\},\qquad
   X_e\sim\operatorname{Hypergeom}(N,N_e,m).

At full catalogue depth :math:`p_e=1` for every represented target.
Enrichment distinguishes labels through their local representation.

A binomial with parameters :math:`m,\pi_e` approximates this tail
when the neighborhood is small relative to the catalogue. Exact-hit
exclusion only changes the benchmark hit list. The fixed reference
fractions remain unchanged. A target can be ranked by :math:`-\log p_e`
when :math:`x_e>0`, with abstention at a tied maximum or without support.

This uses the observed-versus-expected neighborhood principle of
`TCRNET <https://pmc.ncbi.nlm.nih.gov/articles/PMC6156623/>`_ for a
different question. TCRNET tests within-sample neighborhood degree
against a control repertoire. The native comparator offers neighborhood tests
for covariates, including a documented chi-squared example with
epitope as the category. It can also choose radii that control
neighbor discovery in a background repertoire. The VDJmatch design
combines label enrichment from a fixed multi-label catalogue with
its receptor distance and a query-level open-set decision. The
one-sided hypergeometric tail is the Fisher exact enrichment test
for one label inside versus outside the neighborhood. It remains
defined for sparse counts.
The :download:`comparison provenance notebook <../bench/comparisons/comparison-provenance.ipynb>`
identifies the native enrichment and radius workflows.

Released motif compatibility
~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The `November 2026 VDJdb release <https://github.com/antigenomics/vdjdb-db/releases/tag/2026-11-06>`_
provides TCRNET and TCREMP memberships and position weights. Use these
tables to compare a match with the published motif assignments by species,
chain, full junction and V/J identity.

On the 86,923 released TCRNET member keys, the substitution-only
VDJmatch scope ``1,0,0,1`` reconstructs the connected components within
each of the 253 species, chain and peptide groups. This checks the
one-substitution graph after TCRNET's bet gate
has selected the vertices.

The release assigns TCREMP memberships in a prototype-distance embedding.
Use its emitted memberships and position weights for compatibility,
including both mouse chains. The two-dimensional display coordinates
show the first two principal components of the embedding used for clustering.

Reference assumptions
~~~~~~~~~~~~~~~~~~~~~

The exchangeability model supplies a ranking reference, including after
benchmark exact-hit masking. Study composition,
HLA restriction and repeated biological observations can give targets
different exposure to the same kinds of receptors. A stronger call
procedure prespecifies the compatible catalogue and neighborhood
rule. If the search requires a V match, use the same fixed V stratum
in both the neighborhood and the reference fractions. Then calibrate
the maximum target evidence on held-out null
queries after rerunning the entire label search. If the rule searches
several neighborhood sizes, the null replay repeats that search.
Test generated and withheld-specificity nulls separately. The resulting
empirical any-call rate applies to that decision and null population.
This label-selection procedure is a proposed design. The ordered
final-call calibration below is available through the CLI.

Peptide and restriction ambiguity
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Keep all labels attaining the exact maximum when auditing an abstention.
If several winning pMHC labels share one peptide, the peptide is resolved
at the score maximum and the MHC restriction remains ambiguous.
If the maxima span distinct peptides, peptide assignment also abstains.

A peptide-level reduction pools restriction labels and changes the
reported outcome. Evaluate peptide and full pMHC calls separately
against their respective truth criteria.

Sample-level neighborhood association
--------------------------------------

Fix the VDJmatch distance, neighborhood centers and radii before testing
sample covariates. In sample :math:`i`, let :math:`X_i(q,r)` be the
number of distinct eligible receptor keys within radius :math:`r`
of center :math:`q`, and let :math:`N_i` be the total eligible keys
in the corresponding sample or prespecified stratum. For
:math:`N_i>0`, the sample-level neighborhood fraction is

.. math::

   Y_i(q,r)=X_i(q,r)/N_i.

Handle zero-exposure samples by the prespecified design and retain
their counts in cohort accounting. A paired comparison with
:math:`n` donors uses the mean within-donor change,

.. math::

   T(q,r)=\frac{1}{n}\sum_{i=1}^n
          [Y_{i,1}(q,r)-Y_{i,0}(q,r)].

The two indices denote the paired conditions. One donor contributes
one contrast. For a randomized paired design, swap the condition
labels within each donor only as allowed by the randomization. The
exact null is that assignment has no effect on any donor's outcome.
An observational design requires joint swap invariance under its
conditional null. Use the same swaps for all overlapping
neighborhoods. For a global test of any association, use the maximum
absolute statistic across the tested centers and radii. Let
:math:`M_{\rm obs}` be that maximum with the observed labels and
:math:`M_\sigma` its value under an allowed rearrangement
:math:`\sigma\in\mathcal G`, including the identity. The exact
global tail for equally likely assignments is

.. math::

   p_{\rm global} =
     \frac{\#\{\sigma\in\mathcal G:M_\sigma\geq M_{\rm obs}\}}{|\mathcal G|}.

Repeat any label-dependent selection inside each rearrangement.
This formulation targets sample association. It does not turn
receptor keys from the same donor into independent replicates.

Background-controlled radius selection
--------------------------------------

Let :math:`A_r(x)` indicate that the entire annotation rule calls
background query :math:`x` at radius :math:`r`, including target
selection and abstention. Choose the radius using a training
background and freeze the decision before evaluation. On an
independent evaluation null of :math:`B>0` queries, count
:math:`C=\sum_{j=1}^B A_r(x_j)` calls. The observed any-call rate is
:math:`C/B`. For independent queries with a common false-call
probability, a one-sided exact upper confidence limit at confidence
:math:`1-\delta` is

.. math::

   U=\operatorname{Beta}^{-1}(1-\delta;\,C+1,B-C),\qquad 0\leq C<B.

Here :math:`\operatorname{Beta}^{-1}` denotes the beta quantile.
Use :math:`U=1` if :math:`C=B`. A bound for a fixed rule does
not justify selecting a radius on the same evaluation queries.
For clustered queries, use an interval that respects the sampling
design. The expected number of background calls across :math:`Q`
query opportunities at the same marginal rate is estimated by
:math:`QC/B`. Reference-hit counts inside a ball are a separate
quantity.

These are proposed VDJmatch procedures and specify a matched comparison
with the native neighborhood tests and empirical background-radius
workflow. Compare the same samples, truth criteria and background
sources. Measure power or correct-call recall at matched
false-call control before claiming a performance advantage.

Calibration from an ordered null sample
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

For ordinary annotation let :math:`Z(q)` be the largest finite target
score, including a tied maximum, or :math:`-\infty` for an unsupported
query. Each query contributes once. A call additionally requires a
unique winner. Thus the maximum-score tail can exceed the final call rate.
For a separate calibration of final calls, set :math:`Z(q)=-\infty`
on every abstention and apply the same policy to queries and nulls.
For a bank :math:`\mathcal B_s` of :math:`B` draws from null source
:math:`s`, the exceedance indicator and bank rate at finite cutoff
:math:`t` are

.. math::

   C_t(q)=\mathbf 1\{Z(q)\geq t\},
   \qquad
   \widehat f_s(t)=\frac{1}{B}\sum_{q\in\mathcal B_s}C_t(q).

The bank retains all draws, including abstentions and repeated
receptor sequences. For a finite score :math:`z`, the output
uses the inclusive tail count :math:`j_s(z)` and reports

.. math::

   j_s(z)=\sum_{q\in\mathcal B_s}C_z(q),\qquad
   E_s(z)=\frac{j_s(z)}{B}=\widehat f_s(z),\qquad
   P_s(z)=\frac{j_s(z)+1}{B+1}.

Here :math:`E_s` estimates the null exceedance rate at :math:`z`. The add-one tail :math:`P_s` is a rank P-value
under exchangeability with the same complete score and selection
pipeline. Rows without an eligible score report :math:`(E,P)=(0,1)`
as placeholders and always abstain. A finite score above every null
score has :math:`E_s=0` and :math:`P_s=1/(B+1)`.

Ordered calibration uses one declared source and chooses its allowed
count :math:`k<B` before examining the null scores. For independent
draws from that source, put the boundary at
:math:`z_\star=Z_{(B-k)}`, the ascending order statistic of the calibration
scores. Require :math:`Z(q)>z_\star`, excluding the entire boundary
tie. If :math:`f` is the resulting population any-call probability
and :math:`\alpha` its intended cap,

.. math::

   \Pr(f>\alpha)\leq\Pr\{\operatorname{Binomial}(B,\alpha)\leq k\}.

The probability on the left is over calibration samples. The one-sided
upper bound at confidence :math:`1-\delta` is the beta quantile with
shape parameters :math:`k+1` and :math:`B-k`. Exceeding the cap
requires the boundary score to fall below the null
:math:`(1-\alpha)` quantile. In that case at most :math:`k` calibration
scores reach a quantile whose upper tail has mass at least
:math:`\alpha`. The binomial bound is tight for a continuous score
and conservative with ties. See `Tong, Feng and Li, Proposition 1
<https://arxiv.org/abs/1608.03109>`_.

Choose the largest :math:`k` whose binomial tail is at most :math:`\delta`.
For 100,000 nulls, a 1% cap and 95% confidence give :math:`k=948`.
Allowing 1,000 calls instead gives an upper bound of 1.0533%. Use an
abstain-all rule when no count qualifies. Freeze the catalogue, score,
and label decision independently of this sample. A radius family uses
the same argument when its call sets are nested and admit one scalar
score. A family in which adding neighbors can create an abstention
uses an independent evaluation background after radius selection.

Use ``vdjmatch calibrate-ordered-calls`` to fit this boundary and
``vdjmatch apply-call-calibration`` to apply the saved recipe.
When :math:`k` exists and :math:`z=Z(q)` is finite,
:math:`j_s(z)\leq k` exactly when :math:`z>z_\star`. At or below
:math:`z_\star`, at least :math:`k+1` calibration scores count in the
inclusive tail. Above it at most :math:`k` count. Thus the
100,000-query example uses :math:`E_s\leq 0.00948` for eligible scores.
The CLI represents a finite strict boundary by the next larger
binary64 value with an inclusive comparison. When the order
statistic is an abstention, all finite eligible scores pass.
When no count qualifies, or no finite score can exceed the boundary,
the recipe abstains everywhere. Ordinary calibration retains exact
hits in both scoring pipelines. The score replay can also compare
matching exact-excluded banks and queries for diagnostics.

Assignment and complete-query calibration
-----------------------------------------

Use the final call rate after tie abstention for the precision and expected
call counts below. The unfiltered maximum-score tail gives an upper bound
on that rate in the same bank.

Recorded-target precision
-------------------------

Among catalogue positives, let :math:`r_t` be the fraction called
with a recorded target and :math:`u_t` the fraction called with a
different target at cutoff :math:`t`. For a mixture with positive
fraction :math:`\pi` and generated background source :math:`s`, the
fraction of all calls that recover a recorded target is

.. math::

   \operatorname{Precision}_{s,\pi}(t)=
   \frac{\pi r_t}{\pi(r_t+u_t)+(1-\pi)\widehat f_s(t)}.

Precision is undefined when the mixture produces no calls. Count
other-target calls on positives in the denominator. They receive no
credit under the recorded catalogue annotation. The estimates apply
to the stated mixture and its conditional query populations.

Expected counts and repertoire enrichment
-----------------------------------------

For :math:`Q` null receptor opportunities from one source, the
estimated expected number of false calls at a fixed cutoff is
:math:`Q\,\widehat f_s(t)`. Linearity of expectation requires no
independence between opportunities. With :math:`Q_s` opportunities
from each known source, use :math:`\sum_s Q_s\widehat f_s(t)`.
For an unknown mix of represented sources, :math:`Q\max_s\widehat f_s(t)`
bounds that plug-in estimate. Its units are calls. The chance of at
least one call depends on the joint distribution. For
:math:`Q` independent opportunities with common call probability
:math:`f_s(t)` it is :math:`1-(1-f_s(t))^Q`.

Generic multisource reporting takes the maximum of the source-specific
:math:`E_s(z)` and, separately, of the source-specific :math:`P_s(z)`
for each finite score. The ordered CLI fits one source per recipe.
For a hit at finite distance :math:`d`, let :math:`R_e` be the fixed
reference keys for target :math:`e`. Draw receptor :math:`Q_0` under
the declared background law and set :math:`D(Q_0,r)=+\infty` when
key :math:`r` fails the hit rule for that draw. The expected number
of reference hits at least as close is

.. math::

   E_{\rm hits}(d,e)=\sum_{r\in R_e}\Pr[D(Q_0,r)\le d].

This sum uses linearity of expectation and permits dependent hits.
Estimating the probability of at least one hit requires the joint
distribution or a justified approximation. Empirical query-level
FPR comes from replaying the complete pipeline on null queries.
A suitable comparison between methods uses the same null queries,
target catalogue and matched positive recall or a prespecified
operating point. Report the null count and its denominator separately
for each source. For distance-ball E-values with reference-key
exposure, see :doc:`control-calibration`.

For repertoire inference, apply the same membership rule to observed and
mock data. Write :math:`T_0` for observed matched source richness, matched
read count, or the declared finite-effort statistic, and :math:`T_1,\ldots,T_R`
for the same statistic under :math:`R` matched mock draws. The inclusive upper
tail and fold enrichment are

.. math::

   \widehat P_{\rm sample}=\frac{1+\#\{j:T_j\ge T_0\}}{R+1},
   \qquad
   F=\frac{T_0}{R^{-1}\sum_{j=1}^R T_j}.

The ratio is undefined for a zero mock mean. For the accepted
yellow-fever curve-mean decision, let :math:`J_+` contain the mock
indices with at least one matched source row. Use the same add-one
formula with :math:`j\in J_+` and denominator :math:`1+|J_+|`.
For the curve mean, the standardized excess is
:math:`(T_0-\bar T_+)/s_+`, where :math:`\bar T_+` and :math:`s_+`
are the mean and sample standard deviation of those mocks. If the
library has no matched source row, its conditional tail is undefined. If it has a hit
but there are no positive mocks, the conditional tail is one and
the standardized excess is undefined. With fewer than two positive
mocks there is no sample standard deviation. With zero deviation,
a nonzero excess has its signed infinite limit and zero excess
has undefined effect. A call requires a positive
standardized excess and BH-adjusted :math:`P<0.10` in the declared
group and donor/day family, with each endpoint adjusted separately.
Observed-control reference draws use the declared Pgen strata and
hold the repertoire fixed. The resulting test concerns the sample
statistic. A receptor-level threshold defines the membership rule
used for both observed and mock panels.

See :doc:`score-structure` for structural degree, rarefaction and reciprocal k-NN.

Fixed-target and mock-panel replays
-----------------------------------

Use ``score --neighborhood hard`` or ``score --neighborhood early`` for the
experimental unweighted catalogue score. Both modes use native CDR1/CDR2/CDR3
distances, with the junction trimmed by three N-terminal and two C-terminal
residues for alignment. A paired replay compares genuine linked keys. Each
target uses compatible other-peptide reference keys after removing any key
carrying the target peptide. The score adds the half-nearest, half-neighborhood
similarity and either hard-ball or early-area log enrichment with one
distance unit per bit. The search considers every declared pMHC target and
abstains on winning-score ties. The generic benchmark exact-hit mask removes
hits across all pMHC labels while preserving the catalogue pools.

.. _inverse-rank-score:

Inverse-rank neighbourhood score
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The default ``annotate`` and ``score`` reducer (also selected explicitly with
``score --neighborhood inverse-rank``) reads evidence across successive
tie-inclusive target balls. For rank :math:`i`, let :math:`r_i` be
the eligible target distance at that rank and let :math:`h_i,b_i` count
eligible target and control keys within :math:`r_i`. With fixed pool sizes
:math:`N,M`, mean target distance :math:`\mu_i` inside the ball and
distance unit :math:`\lambda` per bit, the rank score is

.. math::

   s_i=-\mu_i+\lambda\log_2\frac{(h_i+1/2)/(N+1)}{(b_i+1/2)/(M+1)}.

The one-half terms are Jeffreys pseudocounts for the two within-radius proportions.
Use a neutral enrichment term for an empty control pool. Let :math:`q` be
the smaller of the eligible target count and :math:`\max(1,\lceil\ln N\rceil)`.
The combined score is :math:`\sum_{i=1}^q s_i/i\, /\, \sum_{i=1}^q 1/i`.
Each repeated radius contributes at every occupied rank. A target with
zero eligible ranks abstains. The library function
``inverse_rank_neighborhood`` also reports the similarity and enrichment
averages separately. Ordinary annotation uses the neighborhood score directly.
The archived contact and motif fusion uses it as one component.

For example, the three target distances in the manuscript workflow are 1.5,
4.2 and 24. Of 23 other-peptide references, one lies at 0.8, one at 6.1 and
the rest beyond both scored radii. The returned score ranks stronger evidence
higher. To reproduce the two-rank calculation:

.. code-block:: python

   from vdjmatch.evalue.neighborhood import inverse_rank_neighborhood

   result = inverse_rank_neighborhood([[1.5, 4.2, 24.0]], [[0.8, 6.1] + [25.0] * 21])
   assert result["used_ranks"][0] == 2
   assert round(result["score"][0], 3) == 0.881

The human ``--reference-balanced`` replay uses native inverse-rank
geometry with a supplied ``--neighborhood-cost-table``. For single
chains, each reference source contributes unit total mass to the keys
it reports in each fixed target or competing pool. Sum contributions
at shared keys and normalize known-key weights to mean one. Keys with
missing source labels use unit weight. The query's score subtracts one
quarter of its median finite target score. This historical arm determines
the winner and exact ties before subtracting the per-query offset.
Two distinct scores can become equal in binary64 after that subtraction,
so its recorded calls use the original comparison. The junction-conditioned
scorer has no median offset. It compares the final binary64 scores
directly and retains equality at the maximum as a tie.

For linked pairs, use unit key weights and combine linked evidence with
twice the weaker same-target marginal. The median offset uses only the
marginal contribution at the central rank or ranks, with all ties sharing
the weight of their rank. A linked-only score contributes zero and a
marginal-only score contributes its full value. The constant offset leaves
winner and tie selection unchanged. Use the same geometry, target scope
and replay options in the query and null manifests. This research replay
does not set an annotation default or a calibrated operating threshold.

``score --neighborhood inverse-rank-distinct`` indexes the same formula
by the first distinct finite target radii. It visits at most
:math:`\max(1,\lceil\ln N\rceil)` radii and includes every tied key in
each ball. Equal radii contribute once, so a repeated zero distance cannot
fill all available ranks when a positive target radius exists. In the
library, pass ``distinct_radii=True`` to the evidence function. This
experimental rule requires its own complete-search calibration.

``score --neighborhood inverse-rank-shell`` keeps the key-ranked
radii and cumulative mean-distance term of ``inverse-rank``. Its
enrichment counts include only keys in the interval from the previous
distinct radius, exclusive, through the current radius, inclusive.
The first radius counts its entire inclusive ball. Repeated radii
reuse the same shell evidence at each occupied rank. The target and
control exposure denominators and half-key smoothing stay fixed.
This experimental rule requires its own complete-search calibration.

The default ``--neighborhood-distance native`` uses the resolved
VDJmatch geometry, with ``cdr12-fmu`` as its default region set.
Choose ``hamming`` or ``levenshtein`` for full-junction unit distances
plus one per resolved V-allele mismatch. Hamming leaves unequal junction
lengths ineligible. For pairs, both chain distances contribute.
``edit-bridge`` adds :math:`e/(1+e)` native units to the native distance,
where :math:`e` sums the full-junction Levenshtein and V-allele costs in
the observed chains. The ``affine-cdr3`` mode retains native CDR1 and CDR2
distances and replaces only the trimmed junction contribution. It scales
the BLOSUM62 penalty to match the mean native substitution cost
over ordered, unequal canonical residues. It selects equal opening and
extension magnitudes by matching the mean one-residue gap cost, rounded
to the nearest feasible integer. As a result, residues in a deleted or
inserted run contribute both the linear gap cost and their BLOSUM62
diagonal score, after applying the region weight. Replay manifests record
the resolved distance settings.

Use ``--search-targets PATH`` to restrict the reported targets and
winning-label search in a neighborhood replay. The TSV declares exact
tuples in ``epitope``, ``mhc_a``, ``mhc_b`` and ``mhc_class`` columns.
Each selected target retains its compatible background from the full
reference, including the exclusion of same-peptide keys across every
restriction. Linked and marginal searches use the same selected axis.
The output uses catalogue order and the manifest binds the target axis
to calibration. Its maxima describe only the selected targets.

Use ``--neighborhood-cost-table PATH`` with a native neighborhood
replay to substitute an explicit integer cost table. The TSV uses
``aa.1``, ``aa.2`` and ``cost`` columns and supplies a nonnegative
cost for every unordered pair of distinct canonical amino acids.
One table supplies the trimmed CDR3 alignment and aligned CDR1/CDR2
costs in each chain. Distances are rescaled before neighborhood
scoring to a maximum substitution cost of four and a weighted
gap cost of 12 per residue. The encoded costs and maximum distance
must fit the alignment engine's signed 32-bit arithmetic.
Junction identity still determines
exact-hit eligibility, including when a distinct residue pair
has cost zero. Manifests bind the table content and scale to the
decision so that calibration requires the same substitution table.

In a single-chain neighborhood replay, use ``--exclude-source-exact REFERENCE_ID``
for a source-specific assay mask. For measured NLV, the reference ID is
``https://github.com/antigenomics/vdjdb-db/issues/252``. A full-junction match
is masked only where the applicable target or control membership has no
independent support. Other junctions and fixed target and control
denominators are retained. This source mask and ``--exclude-exact`` are
mutually exclusive.

For paired neighborhood replay, ``--paired-marginals`` adds marginal support
from the complete TRA and TRB reference catalogues, including unlinked
observations. All three lanes share the union of their pMHC targets.
For a target supported in both marginal lanes, add the two single-chain
scores. When linked and summed marginal evidence are both available, use
two thirds of the linked score and one third of the sum. If only one of
these two pieces of evidence is available, use it directly. A single
marginal chain alone cannot score a paired target. The hit-list mask applies
to both full junctions together for linked keys and to the lane's own full
junction for marginal keys. ``memberships.tsv`` lists linked memberships.
The manifest records the marginal rule and reference sizes for calibration.

Replay each bank using the same neighborhood arm, reference, species, locus
and exact-hit policy. Use ``--maxima-only --null-source NAME`` to export the
null winners without the complete score matrix, then use ``blast`` with
the matched output directories. The calibration binding includes the
neighborhood arm and score-source digests. A supported query's empirical
E-value counts null maxima at least as large as the query maximum and
divides by the total number of null queries. Tied maxima contribute to
the tail and the cutoff. Ties abstain from calls. Unsupported queries
stay in the denominator.

Use ``score-targets RECTANGLE.npz --locus TRA|TRB|paired --output-prefix OUT``
to rank one declared target from comparator distances. Supply the numeric matrix
``native`` on the ``query_id`` by ``reference_key`` axes. The Unicode arrays
``query_junction``, ``reference_junction``, ``query_v`` and ``reference_v``
have one column per chain (TRA then TRB for pairs). Older rectangles can contain
``background`` and ``source_log2``; the score uses neither. The command ranks
by negative nearest distance after the V-region adjustment. Unresolved coordinates
keep the supplied distance. With ``--exclude-exact``, matching junctions are masked
on the hit list.

Use ``repertoire-exact --matcher vdjmatch`` with one pooled human TRB epitope,
``--discovery-curve`` and ``--cutoff-summary`` to score observed and mock panels.
A receptor counts towards a panel when its negative nearest distance is at least
the cutoff recorded for the complete human TRB control. The repertoire test
compares counts and abundances between the observed panel and its matched mocks.

The benchmark alignment and rank weights
----------------------------------------

The TCRvdb, NLV and three-target assays use the native defaults of
``vdjmatch score``: inverse-rank enrichment, VDJAM, CDR1/CDR2 and
MHC-facing framework positions, and automatic junction weighting.
The three bundled AIRR Control count tables define the conditional model.
The reference population and exact-hit policy are assay inputs.
For original empirical similarities :math:`S_{ab}`, the source penalty is
:math:`M_{ab}=100(S_{aa}+S_{bb}-2S_{ab})`. An endpoint in context :math:`h`
contributes :math:`C_h(a,b)=M_{ab}E_h(a,b)/E_*(a,b)`, where :math:`E_h`
and :math:`E_*` are the conditional and pooled expected empirical losses
derived below. Set each cysteine mismatch to the maximum penalty
among the other nineteen residues. This gives
:math:`G=1453.2629253072748`. A gap of length :math:`g` costs :math:`Gg`
before weighting, or :math:`12g` in the reported chain distance.

Trim three residues from the start and two from the end of each junction.
For a shorter core of length :math:`l` and a longer core of length
:math:`l+g`, a gap after residue :math:`b` aligns short-core residue
:math:`j` to :math:`\pi_b(j)=j+g\,\mathbf1_{j>b}`. For unequal lengths
allow boundaries :math:`0\le b\le l` with
:math:`t\le b+3\le l+5-t`, where :math:`t=\min(5,\lfloor(l+5)/2\rfloor)`.
The shorter full junction thus determines the permitted gap positions.
With equally long cores the alignment is position by position.

.. math::

   D_J = Gg + \min_b\sum_{j=1}^l\max(W^x_j,W^y_k)
         \frac{C_{h^x_j}(x_j,y_k)+C_{h^y_k}(x_j,y_k)}{2},
   \qquad k=\pi_b(j),\qquad D = \frac{4}{G}(3D_J+D_V).

TRA uses unit position weights. On human TRB the scorer multiplies
the non-germline probability by positional informativeness, normalizes
to a core mean of one and applies a minimum weight of 0.01.
For human TRB retention the first allele of each gene supplies the profile.
Mouse TRB uses positional informativeness alone because no mouse retention
table is bundled.

The germline cost :math:`D_V` sums aligned CDR1 and CDR2 penalties and
the weighted penalties at MHC-facing framework positions. For BLOSUM62
similarities :math:`B` between residues :math:`a,b`, the native cost is
:math:`G[B(a,a)+B(b,b)-2B(a,b)]/26`. The largest standard-residue
penalty (P versus W) therefore contributes 4 before regional weighting on
the reported scale. This equates maxima, leaving the two distributions
free to differ. The optional ``cdr12plus`` set uses the same conversion
for HV4 in place of the framework term. These framework positions have contact support in at least ten
structures, with weights proportional to contact count plus one half
and normalized to mean one. Linked pairs sum the distances to the two
chains of the same reference pair.

For candidate pMHC :math:`e`, visit the first
:math:`\max(1,\lceil\ln N\rceil)` eligible target ranks, or all available
ranks if fewer. Here :math:`N` counts target keys and :math:`C` counts
compatible other-peptide keys before hit-list filtering. At the distance
to target rank :math:`i`, let :math:`h_i,b_i` count eligible target and
other-peptide keys within that radius, including boundary ties, and let
:math:`\mu_i` be the unweighted mean target distance inside the radius.
The plain replay uses

.. math::

   E_i = \frac{(h_i+1/2)/(N+1)}{(b_i+1/2)/(C+1)},\qquad
   s_i = u\log_2 E_i - \mu_i,\qquad
   S=\frac{\sum_i s_i/i}{\sum_i 1/i}.

Here :math:`u=1` distance unit per bit. With no other-peptide pool set
:math:`E_i=1`. With no eligible target rank the query has no score for
that pMHC. Separate target keys at the same distance visit the same
inclusive ball at each occupied rank.

For a fixed query and :math:`N` independent target keys with a continuous
distance distribution :math:`F`, the target mass within the radius of rank
:math:`i` satisfies :math:`F(r_i)\sim\mathrm{Beta}(i,N+1-i)`.
The expectation of its natural logarithm is :math:`\psi(i)-\psi(N+1)`,
where :math:`\psi` is the digamma function. Consecutive expectations differ
by :math:`\psi(i+1)-\psi(i)=1/i`. The rank weights average local scores
over these expected logarithmic mass increments. The fixed database may
contain dependencies and discrete distances. See equation 17 in
`Kraskov et al. <https://arxiv.org/pdf/cond-mat/0305641#page=4>`_.

With distinct distances, each level has multiplicity one. If a level
occupies scored ranks :math:`a,\ldots,b`, it contributes its local score
once with weight :math:`(H_b-H_{a-1})/H_m`, where :math:`H_0=0` and
:math:`H_j=\sum_{k=1}^j1/k`. The counts and mean distance include the
whole population at that level, including ties extending beyond the last
scored rank. This grouping preserves the exact rank sum and requires no
ordering of equal-cost keys. The local distance discount is exponential,
:math:`2^{s_i/u}=E_i\exp[-(\ln 2)\mu_i/u]`. Rank weights combine
neighbourhoods and the distance factor penalizes distant templates within
each neighbourhood.

Junction-conditioned scoring
----------------------------

Native VDJAM scoring uses the pair-relative loss projection by default.
Use ``score --junction-prior DIRECTORY`` to replace the bundled counts. It requires the native endpoint-penalty
operation in seqtree. The directory supplies ``transitions.tsv``,
``codon-origin-counts.tsv`` and ``position-origin-context.tsv``. The
run manifest identifies the inputs by digest. The prior changes junction substitutions only.
The BLOSUM62 V-region scale and gap penalty stay fixed. The dynamic substitution charge can exceed any
single entry in the frozen table.

Within each species and locus, condition on the three bases' origins and
the preceding coding nucleotide. V and J share the flank prior. TRA has
one insertion. TRB distinguishes the two insertions and the D segment.
Separate categories retain mixed codons and unresolved origin. In an
amino-acid-only search the observed junction length, position and preceding
amino acid determine the mixture over compatible empirical contexts.

For base :math:`b` at origin :math:`o` after base :math:`u`, let
:math:`n_o(u,b)` count the observed transitions in coding direction.
Let :math:`f(b)` be the pooled base frequency in this species and locus.
The transition estimate is :math:`T_o(b\mid u) =
(n_o(u,b)+f(b))/(\sum_v n_o(u,v)+1)`. For codon :math:`c=xyz` in
context :math:`h=(o_1,o_2,o_3,u)`, multiply
:math:`T_{o_1}(x\mid u) T_{o_2}(y\mid x) T_{o_3}(z\mid y)` and
normalize over the 61 sense codons to obtain :math:`m_h(c)`. With
:math:`N_h(c)` observed codons, the fitted distribution is
:math:`\pi_h(c)=(N_h(c)+m_h(c))/(\sum_d N_h(d)+1)`. Thus observed
synonymous codon usage enters directly. These frequencies describe the
sampled repertoires, including selection. Each smoothing step adds one
observation in total.

Let :math:`\pi(c)` be the fitted sense-codon distribution for a context.
At each codon position redraw the nucleotide conditional on the other two
bases under :math:`\pi`. Scale this reversible continuous-time process
to one expected base change at stationarity. This defines a coupling of
alternative codons. The assay does not estimate its time parameter.
Sum over synonymous codons and mix over compatible contexts before
computing the loss. This gives a joint amino-acid distribution :math:`J`.
The pair-relative projection rescales the selected base table. The
insertion-derived base table used in the rearrangement ablation has its
own log-odds construction in :doc:`scoring`.

For an aligned residue pair, average the two endpoint costs and multiply
by the larger of the two position weights. The default uses uniform TRA
weights and a mean-normalized NDN profile on TRB. Costs remain float64
through gap minimization, neighbour selection and target scoring.

Its ingredient is the expected VDJAM loss between two endpoint laws. Normalize
row :math:`a` of :math:`J` to obtain :math:`p`, and row :math:`b` to obtain
:math:`q`. Match their common mass at each identical residue, which costs zero.
With the remaining mass :math:`\delta=\tfrac12\sum_k |p_k-q_k|`, draw
independently from the two residual distributions. If :math:`M` is the
empirical VDJAM penalty table and the positive part is taken elementwise,
the expected cost at this endpoint is

.. math::

   D(a,b) = (p-q)_+^\mathsf{T} M (q-p)_+ / \delta .

Equal rows have zero cost, and point masses on :math:`a,b` recover
:math:`M_{ab}`. The coupling maximizes exact agreements; the independent
residual draws specify how the remaining probability pays the empirical
penalty. See the discrete construction in
`Jacob, O'Leary and Atchade (2020) <https://doi.org/10.1111/rssb.12336>`_.

The projection preserves each empirical
substitution cost at the species/locus mean context. If :math:`D_h(a,b)`
is that conditional expected loss and :math:`D_*(a,b)` is the loss obtained
from the pooled joint law, the endpoint costs
:math:`M_{ab}D_h(a,b)/D_*(a,b)`. A pooled loss of zero supplies a neutral
ratio of one. Identical residues retain a zero cost. This projection has
no additional scale parameter.
