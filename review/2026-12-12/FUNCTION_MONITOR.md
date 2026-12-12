# CLI function assessment monitor

## Inventory (AST, live `src/vdjmatch/cli`)

| Metric | Count |
|---|---:|
| Modules | 50 |
| Functions (incl. nested) | 248 |
| Call sites (ast.Call) | 10138 |
| Resolved intra-CLI edges (def→def) | 144 |
| Package context | 151 modules / 943 functions / 27 543 call sites |

## Assessment status

| Pass | Body-assessed | Notes |
|---|---:|---|
| Prior ~30s reachability pass | **25** | Verb entrypoints + a few dead symbols only |
| This full pass | **248 / 248 (100%)** | Every AST function body read (score 38 + large-batch 58 + remainder 152) |

**Honest prior claim:** the short reachability pass did **not** explore all functions or call-graph edges. This monitor tracks the full set.

## Per-function checklist (all DONE)

| # | Module | Function | Lines | Body stmts | Depth | Status |
|---:|---|---|---:|---:|---|---|
| 1 | `__init__.py` | `cpu_budget` | 4-12 (9) | 3 | body | DONE |
| 2 | `__main__.py` | `__getattr__` | 30-43 (14) | 5 | body | DONE |
| 3 | `__main__.py` | `_flat_table` | 46-56 (11) | 2 | body | DONE |
| 4 | `__main__.py` | `_cmd_update` | 59-67 (9) | 5 | body | DONE |
| 5 | `__main__.py` | `_prepare_reference` | 70-79 (10) | 6 | body | DONE |
| 6 | `__main__.py` | `_cmd_index` | 82-88 (7) | 4 | body | DONE |
| 7 | `__main__.py` | `_cmd_annotate` | 91-101 (11) | 5 | body | DONE |
| 8 | `__main__.py` | `_peak_rss_gb` | 104-126 (23) | 5 | body | DONE |
| 9 | `__main__.py` | `_resolve_params` | 144-152 (9) | 4 | body | DONE |
| 10 | `__main__.py` | `_cmd_match` | 155-403 (249) | 48 | body | DONE |
| 11 | `__main__.py` | `_cmd_precursor` | 418-514 (97) | 14 | body | DONE |
| 12 | `__main__.py` | `_VersionAction.__call__` | 553-570 (18) | 6 | body | DONE |
| 13 | `__main__.py` | `build_parser` | 573-1038 (466) | 171 | body | DONE |
| 14 | `__main__.py` | `subcommands` | 1041-1056 (16) | 5 | body | DONE |
| 15 | `__main__.py` | `main` | 1059-1122 (64) | 17 | body | DONE |
| 16 | `background.py` | `register` | 31-53 (23) | 10 | body | DONE |
| 17 | `background.py` | `_draw` | 56-66 (11) | 7 | body | DONE |
| 18 | `background.py` | `_declare` | 69-86 (18) | 7 | body | DONE |
| 19 | `background.py` | `main` | 89-144 (56) | 20 | body | DONE |
| 20 | `bet.py` | `_single_v` | 8-22 (15) | 9 | body | DONE |
| 21 | `bet.py` | `_repertoire_strata` | 25-29 (5) | 3 | body | DONE |
| 22 | `bet.py` | `register` | 32-65 (34) | 36 | body | DONE |
| 23 | `bet.py` | `main` | 68-218 (151) | 84 | body | DONE |
| 24 | `bet.py` | `main.identities` | 124-124 (1) | 1 | body | DONE |
| 25 | `bet.py` | `main.freeze` | 126-126 (1) | 1 | body | DONE |
| 26 | `bet.py` | `main.measure` | 173-189 (17) | 15 | body | DONE |
| 27 | `blast.py` | `register` | 25-39 (15) | 8 | body | DONE |
| 28 | `blast.py` | `_source` | 42-104 (63) | 23 | body | DONE |
| 29 | `blast.py` | `_calibrate` | 107-129 (23) | 10 | body | DONE |
| 30 | `blast.py` | `main` | 132-158 (27) | 13 | body | DONE |
| 31 | `blast.py` | `_write_calls` | 161-178 (18) | 7 | body | DONE |
| 32 | `calibration.py` | `register` | 10-26 (17) | 16 | body | DONE |
| 33 | `calibration.py` | `paired_call_event` | 33-39 (7) | 1 | body | DONE |
| 34 | `calibration.py` | `paired_pipeline_sources` | 42-46 (5) | 2 | body | DONE |
| 35 | `calibration.py` | `_bound_score_columns` | 49-50 (2) | 1 | body | DONE |
| 36 | `calibration.py` | `pipeline_binding` | 52-131 (80) | 5 | body | DONE |
| 37 | `calibration.py` | `apply_calibration` | 134-178 (45) | 14 | body | DONE |
| 38 | `calibration.py` | `null_tail_probabilities` | 182-186 (5) | 2 | body | DONE |
| 39 | `calibration.py` | `apply_main` | 189-232 (44) | 24 | body | DONE |
| 40 | `calibration.py` | `operating_points` | 235-323 (89) | 30 | body | DONE |
| 41 | `calibration.py` | `operating_points.counts` | 269-271 (3) | 2 | body | DONE |
| 42 | `calibration.py` | `main` | 326-359 (34) | 20 | body | DONE |
| 43 | `cluster.py` | `register` | 18-93 (76) | 18 | body | DONE |
| 44 | `cluster.py` | `main` | 96-243 (148) | 32 | body | DONE |
| 45 | `cohort.py` | `register` | 20-48 (29) | 12 | body | DONE |
| 46 | `cohort.py` | `run` | 51-104 (54) | 23 | body | DONE |
| 47 | `cohort.py` | `_airr` | 107-127 (21) | 4 | body | DONE |
| 48 | `combined.py` | `_raw_control` | 9-53 (45) | 25 | body | DONE |
| 49 | `competitive.py` | `register` | 8-27 (20) | 15 | body | DONE |
| 50 | `competitive.py` | `mouse_paired_main` | 30-66 (37) | 11 | body | DONE |
| 51 | `competitive.py` | `_read` | 69-76 (8) | 5 | body | DONE |
| 52 | `competitive.py` | `_output` | 79-85 (7) | 5 | body | DONE |
| 53 | `competitive.py` | `assay_main` | 88-104 (17) | 12 | body | DONE |
| 54 | `competitive.py` | `_motifs_from_paired_reference` | 107-138 (32) | 14 | body | DONE |
| 55 | `competitive.py` | `paired_main` | 141-175 (35) | 14 | body | DONE |
| 56 | `control_calibration.py` | `_scores` | 13-25 (13) | 5 | body | DONE |
| 57 | `control_calibration.py` | `main` | 28-249 (222) | 105 | body | DONE |
| 58 | `control_model.py` | `register` | 8-17 (10) | 9 | body | DONE |
| 59 | `control_model.py` | `main` | 20-78 (59) | 34 | body | DONE |
| 60 | `control_model.py` | `main.write` | 45-49 (5) | 3 | body | DONE |
| 61 | `control_model.py` | `load_control_model` | 81-174 (94) | 24 | body | DONE |
| 62 | `control_model.py` | `load_control_model.checked` | 111-116 (6) | 4 | body | DONE |
| 63 | `control_model.py` | `load_control_model.table` | 117-124 (8) | 4 | body | DONE |
| 64 | `coverage.py` | `register` | 7-25 (19) | 18 | body | DONE |
| 65 | `coverage.py` | `add_graph_options` | 28-41 (14) | 11 | body | DONE |
| 66 | `coverage.py` | `main` | 44-47 (4) | 2 | body | DONE |
| 67 | `coverage.py` | `_main` | 50-272 (223) | 75 | body | DONE |
| 68 | `coverage.py` | `_main.stable_seed` | 84-86 (3) | 1 | body | DONE |
| 69 | `coverage.py` | `_main.edge_sink` | 149-154 (6) | 1 | body | DONE |
| 70 | `coverage.py` | `validate_options` | 275-310 (36) | 15 | body | DONE |
| 71 | `database.py` | `register` | 7-28 (22) | 21 | body | DONE |
| 72 | `database.py` | `prepare` | 31-59 (29) | 14 | body | DONE |
| 73 | `database.py` | `exact_clonotypes` | 62-77 (16) | 9 | body | DONE |
| 74 | `database.py` | `main` | 80-169 (90) | 52 | body | DONE |
| 75 | `diagnostics.py` | `register` | 5-10 (6) | 5 | body | DONE |
| 76 | `diagnostics.py` | `main` | 13-31 (19) | 8 | body | DONE |
| 77 | `dist.py` | `register` | 21-45 (25) | 17 | body | DONE |
| 78 | `dist.py` | `_receptors` | 48-58 (11) | 4 | body | DONE |
| 79 | `dist.py` | `main` | 61-138 (78) | 31 | body | DONE |
| 80 | `epitope.py` | `pool_epitopes` | 9-49 (41) | 19 | body | DONE |
| 81 | `epitope.py` | `load_reference` | 52-66 (15) | 8 | body | DONE |
| 82 | `epitope.py` | `add_options` | 69-73 (5) | 2 | body | DONE |
| 83 | `epitope.py` | `write_tables` | 76-88 (13) | 6 | body | DONE |
| 84 | `equal_tail.py` | `_queries` | 11-58 (48) | 22 | body | DONE |
| 85 | `evalue.py` | `register` | 29-53 (25) | 13 | body | DONE |
| 86 | `evalue.py` | `_junctions` | 56-73 (18) | 6 | body | DONE |
| 87 | `evalue.py` | `main` | 76-119 (44) | 18 | body | DONE |
| 88 | `first_hit.py` | `register` | 18-40 (23) | 15 | body | DONE |
| 89 | `first_hit.py` | `_digest` | 43-55 (13) | 4 | body | DONE |
| 90 | `first_hit.py` | `_control` | 58-61 (4) | 2 | body | DONE |
| 91 | `first_hit.py` | `main` | 64-292 (229) | 46 | body | DONE |
| 92 | `fixed_scope.py` | `register` | 7-23 (17) | 14 | body | DONE |
| 93 | `fixed_scope.py` | `main` | 26-114 (89) | 40 | body | DONE |
| 94 | `graph_noise.py` | `register` | 7-14 (8) | 7 | body | DONE |
| 95 | `graph_noise.py` | `main` | 17-50 (34) | 20 | body | DONE |
| 96 | `historical.py` | `assayed_targets` | 3-51 (49) | 18 | body | DONE |
| 97 | `matrix_scale.py` | `register` | 12-34 (23) | 10 | body | DONE |
| 98 | `matrix_scale.py` | `composition` | 37-54 (18) | 8 | body | DONE |
| 99 | `matrix_scale.py` | `main` | 57-96 (40) | 17 | body | DONE |
| 100 | `matrix_scale.py` | `_write_costs` | 99-120 (22) | 10 | body | DONE |
| 101 | `matrix_scale.py` | `_scores` | 123-156 (34) | 10 | body | DONE |
| 102 | `motif_depth.py` | `register` | 4-9 (6) | 5 | body | DONE |
| 103 | `motif_depth.py` | `catalog_depth` | 12-52 (41) | 13 | body | DONE |
| 104 | `motif_depth.py` | `catalog_depth.expected_count` | 41-42 (2) | 1 | body | DONE |
| 105 | `motif_depth.py` | `main` | 55-73 (19) | 14 | body | DONE |
| 106 | `motifs.py` | `register` | 7-16 (10) | 9 | body | DONE |
| 107 | `motifs.py` | `main` | 19-81 (63) | 38 | body | DONE |
| 108 | `neighbours.py` | `_grouped_detailed_eligible` | 9-15 (7) | 1 | body | DONE |
| 109 | `neighbours.py` | `register` | 18-115 (98) | 55 | body | DONE |
| 110 | `neighbours.py` | `_paired_input` | 118-182 (65) | 25 | body | DONE |
| 111 | `neighbours.py` | `main` | 185-1248 (1064) | 155 | body | DONE |
| 112 | `neighbours.py` | `main.reference_selection` | 359-363 (5) | 3 | body | DONE |
| 113 | `neighbours.py` | `main.prepare` | 373-379 (7) | 2 | body | DONE |
| 114 | `neighbours.py` | `main.features` | 485-492 (8) | 3 | body | DONE |
| 115 | `neighbours.py` | `main.boundaries` | 521-524 (4) | 2 | body | DONE |
| 116 | `neighbours.py` | `main.counts` | 525-566 (42) | 9 | body | DONE |
| 117 | `neighbours.py` | `main.populations` | 567-569 (3) | 1 | body | DONE |
| 118 | `neighbours.py` | `main.consume_evidence` | 692-700 (9) | 6 | body | DONE |
| 119 | `ordered_calls.py` | `register` | 7-17 (11) | 9 | body | DONE |
| 120 | `ordered_calls.py` | `fit_ordered_calls` | 20-90 (71) | 27 | body | DONE |
| 121 | `ordered_calls.py` | `main` | 93-118 (26) | 15 | body | DONE |
| 122 | `paired_labels.py` | `register` | 7-14 (8) | 7 | body | DONE |
| 123 | `paired_labels.py` | `main` | 17-69 (53) | 33 | body | DONE |
| 124 | `paired_order.py` | `register` | 7-16 (10) | 6 | body | DONE |
| 125 | `paired_order.py` | `main` | 19-31 (13) | 7 | body | DONE |
| 126 | `paired_score.py` | `register` | 7-14 (8) | 7 | body | DONE |
| 127 | `paired_score.py` | `linked_first_scores` | 17-48 (32) | 13 | body | DONE |
| 128 | `paired_score.py` | `conditional_linked_calls` | 51-90 (40) | 12 | body | DONE |
| 129 | `paired_score.py` | `conditional_linked_calls.groups` | 56-69 (14) | 6 | body | DONE |
| 130 | `paired_score.py` | `conditional_linked_calls.groups.select` | 60-61 (2) | 1 | body | DONE |
| 131 | `paired_score.py` | `main` | 93-149 (57) | 25 | body | DONE |
| 132 | `pgen.py` | `register` | 7-20 (14) | 12 | body | DONE |
| 133 | `pgen.py` | `main` | 23-187 (165) | 66 | body | DONE |
| 134 | `radius.py` | `register` | 7-22 (16) | 13 | body | DONE |
| 135 | `radius.py` | `main` | 25-144 (120) | 34 | body | DONE |
| 136 | `reference_calls.py` | `register` | 7-27 (21) | 17 | body | DONE |
| 137 | `reference_calls.py` | `main` | 30-125 (96) | 48 | body | DONE |
| 138 | `reference_calls.py` | `_stem4` | 128-237 (110) | 50 | body | DONE |
| 139 | `reference_calls.py` | `_stem4.prepare` | 150-155 (6) | 2 | body | DONE |
| 140 | `reference_calls.py` | `_stem4_paired` | 241-356 (116) | 51 | body | DONE |
| 141 | `reference_calls.py` | `_stem4_paired.resolve` | 272-278 (7) | 3 | body | DONE |
| 142 | `reference_calls.py` | `_stem4_paired.score` | 279-297 (19) | 7 | body | DONE |
| 143 | `reference_confusion.py` | `register` | 7-16 (10) | 9 | body | DONE |
| 144 | `reference_confusion.py` | `main` | 19-58 (40) | 19 | body | DONE |
| 145 | `reference_density.py` | `register` | 11-28 (18) | 16 | body | DONE |
| 146 | `reference_density.py` | `main` | 31-105 (75) | 40 | body | DONE |
| 147 | `reference_pairing.py` | `register` | 16-29 (14) | 12 | body | DONE |
| 148 | `reference_pairing.py` | `_communities` | 32-75 (44) | 20 | body | DONE |
| 149 | `reference_pairing.py` | `pairing_tables` | 78-126 (49) | 17 | body | DONE |
| 150 | `reference_pairing.py` | `main` | 129-188 (60) | 30 | body | DONE |
| 151 | `reference_profiles.py` | `register` | 7-17 (11) | 9 | body | DONE |
| 152 | `reference_profiles.py` | `main` | 20-71 (52) | 31 | body | DONE |
| 153 | `reference_profiles.py` | `main.freeze` | 39-41 (3) | 2 | body | DONE |
| 154 | `reference_rule_scores.py` | `register` | 7-32 (26) | 17 | body | DONE |
| 155 | `reference_rule_scores.py` | `main` | 35-371 (337) | 120 | body | DONE |
| 156 | `reference_rule_scores.py` | `main.policy_freeze` | 92-93 (2) | 1 | body | DONE |
| 157 | `reference_rule_scores.py` | `main.freeze` | 112-115 (4) | 2 | body | DONE |
| 158 | `reference_rule_scores.py` | `main.component_freeze` | 128-129 (2) | 1 | body | DONE |
| 159 | `reference_rule_scores.py` | `main.resolve` | 164-175 (12) | 2 | body | DONE |
| 160 | `reference_rule_scores.py` | `main.metadata` | 187-188 (2) | 1 | body | DONE |
| 161 | `reference_rule_scores.py` | `main.write_part` | 209-212 (4) | 3 | body | DONE |
| 162 | `reference_rule_scores.py` | `main.export` | 213-224 (12) | 6 | body | DONE |
| 163 | `reference_rule_scores.py` | `main.consume` | 225-233 (9) | 4 | body | DONE |
| 164 | `reference_rule_scores.py` | `main.stream_backend` | 236-237 (2) | 1 | body | DONE |
| 165 | `reference_rule_scores.py` | `main.component_consume` | 283-293 (11) | 8 | body | DONE |
| 166 | `repertoire_exact.py` | `register` | 8-44 (37) | 36 | body | DONE |
| 167 | `repertoire_exact.py` | `_selection_options` | 48-58 (11) | 6 | body | DONE |
| 168 | `repertoire_exact.py` | `_source` | 61-72 (12) | 7 | body | DONE |
| 169 | `repertoire_exact.py` | `_functional_genes` | 75-84 (10) | 4 | body | DONE |
| 170 | `repertoire_exact.py` | `_joint_pgen` | 87-110 (24) | 7 | body | DONE |
| 171 | `repertoire_exact.py` | `_summaries` | 113-146 (34) | 5 | body | DONE |
| 172 | `repertoire_exact.py` | `_adjust_summary` | 149-164 (16) | 5 | body | DONE |
| 173 | `repertoire_exact.py` | `main` | 167-536 (370) | 187 | body | DONE |
| 174 | `repertoire_reference.py` | `_genes` | 5-15 (11) | 8 | body | DONE |
| 175 | `repertoire_reference.py` | `_read_control` | 17-58 (42) | 10 | body | DONE |
| 176 | `repertoire_reference.py` | `_observations` | 60-78 (19) | 13 | body | DONE |
| 177 | `repertoire_reference.py` | `main` | 80-223 (144) | 76 | body | DONE |
| 178 | `repertoire_reference.py` | `main.identities` | 122-122 (1) | 1 | body | DONE |
| 179 | `repertoire_reference.py` | `main.freeze` | 127-127 (1) | 1 | body | DONE |
| 180 | `repertoire_reference.py` | `main.progress` | 168-169 (2) | 1 | body | DONE |
| 181 | `repertoire_reference.py` | `main.cohort_progress` | 182-183 (2) | 1 | body | DONE |
| 182 | `repertoire_report.py` | `register` | 7-13 (7) | 6 | body | DONE |
| 183 | `repertoire_report.py` | `render` | 16-72 (57) | 18 | body | DONE |
| 184 | `repertoire_report.py` | `main` | 75-79 (5) | 4 | body | DONE |
| 185 | `repertoire_tcrnet.py` | `register` | 7-20 (14) | 14 | body | DONE |
| 186 | `repertoire_tcrnet.py` | `main` | 23-90 (68) | 44 | body | DONE |
| 187 | `repertoire_tcrnet.py` | `main.identities` | 44-44 (1) | 1 | body | DONE |
| 188 | `repertoire_tcrnet.py` | `main.freeze` | 46-46 (1) | 1 | body | DONE |
| 189 | `rule_options.py` | `add_rule_options` | 30-57 (28) | 7 | body | DONE |
| 190 | `rule_options.py` | `resolve_matrix` | 60-77 (18) | 4 | body | DONE |
| 191 | `score.py` | `register` | 21-89 (69) | 26 | body | DONE |
| 192 | `score.py` | `_reference_keys` | 92-110 (19) | 11 | body | DONE |
| 193 | `score.py` | `_declared_targets` | 113-118 (6) | 3 | body | DONE |
| 194 | `score.py` | `_reference_catalogue` | 121-126 (6) | 2 | body | DONE |
| 195 | `score.py` | `_catalogue` | 129-176 (48) | 20 | body | DONE |
| 196 | `score.py` | `_regional_corrections` | 177-205 (29) | 6 | body | DONE |
| 197 | `score.py` | `_experimental_distances` | 208-235 (28) | 9 | body | DONE |
| 198 | `score.py` | `_junction_codes` | 238-249 (12) | 3 | body | DONE |
| 199 | `score.py` | `_coded` | 252-256 (5) | 2 | body | DONE |
| 200 | `score.py` | `_prior_penalties` | 259-268 (10) | 6 | body | DONE |
| 201 | `score.py` | `_endpoint_penalties` | 271-290 (20) | 10 | body | DONE |
| 202 | `score.py` | `_distance_blocks` | 293-393 (101) | 27 | body | DONE |
| 203 | `score.py` | `_source_exact_masks` | 396-418 (23) | 11 | body | DONE |
| 204 | `score.py` | `_search_target_indices` | 421-438 (18) | 11 | body | DONE |
| 205 | `score.py` | `_background_probes` | 441-451 (11) | 3 | body | DONE |
| 206 | `score.py` | `_background_distances` | 454-485 (32) | 9 | body | DONE |
| 207 | `score.py` | `_finish_scores` | 488-501 (14) | 4 | body | DONE |
| 208 | `score.py` | `_panel_channel` | 504-519 (16) | 7 | body | DONE |
| 209 | `score.py` | `_panel_bits` | 522-540 (19) | 5 | body | DONE |
| 210 | `score.py` | `resolve_scoring_rule` | 543-618 (76) | 14 | body | DONE |
| 211 | `score.py` | `_neighborhood_blocks` | 621-849 (229) | 30 | body | DONE |
| 212 | `score.py` | `_neighborhood_blocks.reduce_part` | 772-783 (12) | 3 | body | DONE |
| 213 | `score.py` | `_neighborhood_blocks.score_targets` | 812-838 (27) | 1 | body | DONE |
| 214 | `score.py` | `_collect_neighborhood` | 852-875 (24) | 8 | body | DONE |
| 215 | `score.py` | `_paired_neighborhood_catalogues` | 878-887 (10) | 6 | body | DONE |
| 216 | `score.py` | `_paired_neighborhood_components` | 890-914 (25) | 7 | body | DONE |
| 217 | `score.py` | `_paired_neighborhood_components.lane_blocks` | 898-905 (8) | 2 | body | DONE |
| 218 | `score.py` | `_combine_paired_neighborhood` | 917-923 (7) | 5 | body | DONE |
| 219 | `score.py` | `_paired_neighborhood_blocks` | 926-941 (16) | 1 | body | DONE |
| 220 | `score.py` | `_winning_scores` | 942-952 (11) | 7 | body | DONE |
| 221 | `score.py` | `_maxima_table` | 955-956 (2) | 1 | body | DONE |
| 222 | `score.py` | `_call_table` | 959-996 (38) | 13 | body | DONE |
| 223 | `score.py` | `_target_axis` | 999-1004 (6) | 4 | body | DONE |
| 224 | `score.py` | `_score_sources` | 1007-1016 (10) | 6 | body | DONE |
| 225 | `score.py` | `_score_binding` | 1019-1081 (63) | 16 | body | DONE |
| 226 | `score.py` | `main` | 1084-1368 (285) | 78 | body | DONE |
| 227 | `score.py` | `main.pool_weights` | 1241-1243 (3) | 1 | body | DONE |
| 228 | `score.py` | `_all_valid` | 1371-1375 (5) | 2 | body | DONE |
| 229 | `score_policy.py` | `apply_reference_policy` | 20-98 (79) | 25 | body | DONE |
| 230 | `score_policy.py` | `apply_reference_policy.keys` | 47-49 (3) | 1 | body | DONE |
| 231 | `score_policy.py` | `apply_reference_policy.component` | 58-59 (2) | 1 | body | DONE |
| 232 | `score_policy.py` | `register` | 101-107 (7) | 6 | body | DONE |
| 233 | `score_policy.py` | `main` | 110-138 (29) | 19 | body | DONE |
| 234 | `score_targets.py` | `register` | 18-64 (47) | 13 | body | DONE |
| 235 | `score_targets.py` | `main` | 67-174 (108) | 41 | body | DONE |
| 236 | `score_targets.py` | `main.finite` | 154-155 (2) | 1 | body | DONE |
| 237 | `search.py` | `register` | 17-42 (26) | 17 | body | DONE |
| 238 | `search.py` | `_sequences` | 45-60 (16) | 9 | body | DONE |
| 239 | `search.py` | `_positional_scores` | 63-113 (51) | 18 | body | DONE |
| 240 | `search.py` | `main` | 116-333 (218) | 48 | body | DONE |
| 241 | `search.py` | `main.accepted` | 187-192 (6) | 1 | body | DONE |
| 242 | `structure.py` | `reference_groups` | 7-21 (15) | 4 | body | DONE |
| 243 | `structure.py` | `register` | 24-49 (26) | 22 | body | DONE |
| 244 | `structure.py` | `main` | 52-565 (514) | 105 | body | DONE |
| 245 | `structure.py` | `main.mark` | 76-80 (5) | 4 | body | DONE |
| 246 | `structure.py` | `main.names` | 373-375 (3) | 1 | body | DONE |
| 247 | `support.py` | `register` | 7-15 (9) | 8 | body | DONE |
| 248 | `support.py` | `main` | 18-48 (31) | 17 | body | DONE |

## Call-graph note

Resolved **144** edges among CLI-defined callables (same-module name + simple `from .mod import` resolve).
Most of the **10 138** AST call sites target Polars/stdlib/library APIs outside this resolve — those are connections **out** of CLI, not missing assessments.
Functions with zero resolved intra-CLI in/out edges: **115** (typical: thin `register`, leaf helpers only called from outside resolve, or dynamic `func=` dispatch).

## Batch reports (agent store)

- `internal/score-py-function-body-assessment.md` (38)
- `internal/cli-live-body-assessment-batch.md` (58)
- `internal/cli-remaining-function-body-assessment.md` (152)
