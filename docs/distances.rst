Find nearby receptors
=====================

Use ``vdjmatch.receptor_distances`` to find neighbors within a repertoire or
compare queries with a second table. Each output row identifies one query,
one reference and their distance. Smaller distances indicate more similar
receptors under the chosen scoring rule. A distance alone cannot establish
that two receptors recognize the same antigen.

Find the closest other row
--------------------------

This synthetic example has four human TRB rows. Three share a junction and V
gene. We ask for the closest other row at distance zero and keep every query
in the result.

.. code-block:: python

   import polars as pl
   from vdjmatch import receptor_distances

   receptors = pl.DataFrame({
       "id": ["01", "2", "1", "3"],
       "junction_aa": [
           "CASSLGQAYEQYF", "CASRPTSGLYNSPLHF",
           "CASSLGQAYEQYF", "CASSLGQAYEQYF",
       ],
       "v_call": ["TRBV7-9"] * 4,
   })
   edges = receptor_distances(
       receptors, id_col="id", exclude_self=True,
       nearest=1, radius=0, keep_unmatched=True,
   )
   print(edges.rows())

.. code-block:: text

   [('01', '1', 0.0), ('01', '3', 0.0), ('2', None, None),
    ('1', '01', 0.0), ('1', '3', 0.0), ('3', '01', 0.0), ('3', '1', 0.0)]

Each of the three repeated receptors has two equally close neighbors.
``nearest=1`` keeps both ties. Row ``2`` has no other row at distance zero,
so its reference and distance are null. Omitting ``keep_unmatched`` drops
that row from the output. Omitting ``radius`` lets row ``2`` find its closest
neighbors at a positive distance.

To run the same search from the shell, first save the example with
``receptors.write_csv("receptors.tsv", separator="\t")``.

.. code-block:: sh

   vdjmatch dist receptors.tsv --id-col id --exclude-self \
       --nearest 1 --radius 0 --keep-unmatched --output edges.tsv

The command writes blocks to a fresh TSV file. Nulls appear as empty fields.
Read the ID columns as strings to keep ``01`` distinct from ``1``.

Compare two tables
------------------

Supply a reference to search another set of receptors. Here the query is
the second row and the references are the other three rows.

.. code-block:: python

   hits = receptor_distances(
       receptors.slice(1, 1), receptors.filter(pl.col("id") != "2"),
       id_col="id", reference_id_col="id", nearest=1,
   )
   assert hits["reference"].to_list() == ["01", "1", "3"]

The two axes have independent IDs. Each defaults to its zero-based row
position. Named IDs must be unique and nonempty within each table. With
one table, ``id_col`` labels both axes by default. Only a one-table search
can use ``exclude_self``, which removes the diagonal by row position.
Supplying the same file twice still requests a two-table search.

Choose inputs and limits
------------------------

* Supply Polars DataFrames or paths to TSV, CSV or Parquet tables. Use full
  amino acid junctions including the conserved anchors. The default columns
  are ``junction_aa`` and ``v_call``. Specify ``junction_col`` and ``v_col``
  for other column names.
* The defaults are ``species="human"`` and ``locus="TRB"``. Choose
  ``species="mouse"`` for mouse data or ``locus="TRA"`` for alpha chains.
  For ``locus="paired"``, put both chains on the same row. Use
  ``junction_aa_alpha``, ``v_call_alpha``, ``junction_aa_beta`` and
  ``v_call_beta``. The alpha column options are ``alpha_junction_col`` and
  ``alpha_v_col``. The ordinary column options select the beta chain.
* ``radius`` includes the boundary. The scoring scale assigns four units to
  the substitution table's maximum cost before position and region weights.
  ``nearest=K`` keeps up to K neighbors per query plus all ties at the
  cutoff. Both filters apply together. Output follows query order and
  then reference order, even when selecting the closest neighbors.
* Without filters, two tables with *m* and *n* rows produce *m* × *n* pairs.
  Python collects the result in memory. The :doc:`dist command <cli>`
  streams the output and accepts the same options with hyphens, including
  ``--reference`` and ``--reference-id-col``. Filters limit output size while
  the scorer still evaluates the query and reference pairs in blocks.

Count overlapping matches by sample
------------------------------------

Suppose the first two repeated receptors form a query panel. A reference
row can match both queries. To measure how many reads those rows represent,
count the union within each sample. Use the same ID columns in both steps.

.. code-block:: python

   from vdjmatch import summarize_neighborhoods

   panel = receptors.filter(pl.col("id").is_in(["01", "1"]))
   samples = receptors.with_columns(
       sample_id=pl.Series(["a", "b", "a", "a"]),
       reads=pl.Series([5, 11, 3, 2]),
   )
   links = receptor_distances(panel, samples, id_col="id", reference_id_col="id", radius=0)
   coverage = summarize_neighborhoods(
       links, panel, samples, id_col="id", reference_id_col="id", count_col="reads",
   )
   assert coverage.select("sample_id", "n_matched", "matched_count", "total_count").rows() == [
       ("a", 3, 10, 10), ("b", 0, 0, 11),
   ]

Sample a has six links from two queries to three rows. Those three rows
represent ten reads once combined. Sample b contributes all eleven of
its reads to the denominator even though no query selected its receptor.

.. list-table:: Reading a summary row
   :header-rows: 1
   :widths: 32 68

   * - Field
     - Meaning
   * - ``query_group``
     - Query label from ``group_col``, or ``all`` for the entire panel.
   * - ``sample_id``
     - Reference group from ``sample_col``. Use ``None`` in Python for one collection.
   * - ``n_queries``
     - Original query rows in this group.
   * - ``n_supported_queries``
     - Distinct queries with a link to this sample.
   * - ``n_receptors``
     - All reference rows in this sample.
   * - ``n_matched``
     - Distinct reference rows selected by at least one query in this group.
   * - ``total_count``
     - Sum of nonnegative integer counts across the sample. Each row weighs one by default.
   * - ``matched_count``
     - Sum of the counts of selected reference rows, counting each row once.
   * - ``matched_fraction``
     - Matched count divided by total count. A zero denominator gives a null fraction.
   * - ``nearest_distance``
     - Smallest distance among retained links, or null if no link exists.

IDs identify rows across the whole table, even when two samples contain
the same junction. A row can contribute to multiple query groups, so
summing groups can double count it. Omit the group column to get the union.
When using row positions, keep input order unchanged between steps.
Store only the links needed for your question. The summary reads those
links into memory and produces one row per group and sample combination.

See :doc:`paired mouse receptors <notebooks/paired_neighbors>` for a complete
published panel and :doc:`the CLI reference <cli>` for ``vdjmatch summarize``.
