---
title: "Carotenoid gain and loss without ggpp_synthase: re-run on the current placement files"
subtitle: "Branch pathway-census-pigment-replace. PROVISIONAL. Owner approval 2026-11-29."
date: 2026-11-29
---

::: {.callout-important}
## Status and limits

- Labels: MEASURED = computed from files named here. UNVERIFIED = not tested. All results are PROVISIONAL.
- `reports/carotenoid/REPORT.md` was not edited. The new wording in section 6 is for the main session to apply.
- The figures (9, 10, 11, 13, 13b) were not redrawn. They still show five steps. Redraw them with the four-step scripts before the new captions are true.
- The as-specified (stationary, unmatched) null was not re-run. Only the prevalence-matched null (the main reading) was re-run (section 4).
- Pagel (3 core pairs) was not re-run. UNVERIFIED that a re-run gives the earlier numbers; the calls and the tree are identical, so the input is identical.
:::

## 1. What was run

Method: the four-step run `carotenoid_noMicro_blasto` of 2026-11-22, with one change. The four `assigned.PROVISIONAL.tsv` files come from the epa-ng 0.999/10000 re-placement of 2026-11-28 (`results/step5/epa999/carotenoid/`) instead of the files of 2026-11-22 (in `wt_realdata`, `results/step5/carotenoid/`). Tree, root, models, 0.8 rule, 10,000 permutations and seeds are the same. The record is `results/gainloss/carotenoid_noMicro_blasto_4steps_v2/RUN.md`.

Check of the calls pipeline (MEASURED): with the OLD assigned files, `make_calls_table.py` followed by `drop_phylum_calls.py` in this worktree reproduces the old `calls.tsv` byte for byte (`cmp`). The table builder gives the same table as in the old run.

## 2. Placement files: old against current, per step

MEASURED, `results/gainloss/carotenoid_noMicro_blasto_4steps_v2/compare_vs_4steps.assigned_compare.tsv`. Old = file in `wt_realdata` (epa-ng default, 0.99 and 7 placements). New = file in `results/step5/epa999` (0.999 and 10,000). Rows are matched by protein id.

| Step (tree) | Rows old / new | Rows in one file only | Label differences | Rows with another support value | Largest support difference | Assigned rows old / new | Genomes with an assigned row old / new | Genomes in one set only |
|---|---|---|---|---|---|---|---|---|
| `phytoene_synthase` (`phytoene_synthase_v2`) | 10,863 / 10,863 | 0 | 0 | 2,227 | 0.329 | 10,815 / 10,815 | 10,003 / 10,003 | 0 |
| `phytoene_desaturase` (`phytoene_desaturase`) | 9,784 / 9,784 | 0 | 0 | 979 | 0.016 | 9,760 / 9,760 | 9,473 / 9,473 | 0 |
| `lycopene_cyclase` (`lycopene_cyclase_v2`) | 9,530 / 9,530 | 0 | 0 | 1,659 | 0.060 | 9,492 / 9,492 | 9,277 / 9,277 | 0 |
| `cart` (`cart`) | 5,533 / 5,533 | 0 | 0 | 280 | 0.020 | 5,303 / 5,303 | 4,610 / 4,610 | 0 |

Reading: no step has a different label, step id, fusion flag, row or genome. Only the support value of some rows differs. The calls use only the label `assigned` per genome, so the calls table is identical (`cmp` of `calls.tsv`). This agrees with the note of 2026-11-28: for these trees the target rows, unassigned rows and genome counts did not change (`results/step5/epa999/epa999_summary_all.tsv`, rows `phytoene_synthase_v2`, `phytoene_desaturase`, `lycopene_cyclase_v2`, `cart`).

Not covered (UNVERIFIED): the four carotenoid steps were not re-searched, and their domains were not cut again from the current protein files. They use the old domains with the new epa-ng setting. Only the ggpp, astaxanthin and melanin/mycosporine steps were re-searched on the 58, 58 and 53 changed genomes.

## 3. Result: the same as the earlier four-step run

MEASURED, with `cmp` and `compare_vs_4steps.counts_compare.tsv`.

- `calls.tsv`, `dropped_tips.txt`, `tree.noMicrosporidia.nwk` and `tree.rooted.primary.nwk`: identical to the old run. The tree has 1,613 tips; 1,609 have data.
- `co_events.tsv` (both roots, all pairs and event types: observed, expected, permutation mean, p, q): byte-identical to the old file.
- `edge_events_primary.tsv` and `threshold_sensitivity.tsv`: byte-identical.
- `gainloss_counts.tsv`: the count columns (tips, present, absent, gains, losses, uncertain, parsimony counts, edges, best model by AIC) are equal in 16 of 16 rows (2 roots, 4 steps, 2 models). The fitted rates, log-likelihoods and AIC differ in the sixth digit or later (largest relative difference 1.2e-4, an ER rate of `phytoene_desaturase`; this is optimizer noise). The time column differs.
- Model choice: ARD is better than ER by AIC for every step, as before. AIC ER minus AIC ARD: phytoene_synthase 53.1, phytoene_desaturase 106.9, lycopene_cyclase 92.2, cart 154.0.
- Gains / losses / uncertain branches (ARD, Blastocladiomycota root): phytoene_synthase 13 / 85 / 77; phytoene_desaturase 13 / 117 / 64; lycopene_cyclase 15 / 103 / 75; cart 5 / 39 / 17.
- Co-events (permutation, 10,000 permutations, BH over 24 tests): co-gain 9, 9, 8 and co-loss 62, 68, 69 for the three core pairs; `cart` co-loss 3, 6, 3. The q of the core pairs is 0.0004. Desaturase and `cart` co-loss: p 0.0176, q 0.0528.
- Simulation null (prevalence-matched, N = 2,000 in 8 tasks of 250, base seed 20261122 plus 1000 times the task number, as before): re-run; p is equal to the old four-step null in 20 of 24 rows and differs by at most 0.002 in the others (section 4).

**Conclusion: gains, losses, co-event counts, model choice and permutation p and q values are identical to the earlier four-step run. The simulation-null p values are equal in 20 of 24 rows and differ by at most 0.002 in 4 rows (no change in any conclusion). The only input difference is the support value of some placement rows.**

## 4. Simulation null: re-run against the old four-step null and the old five-step null

Variant `stationary_match0.1`. A cell with three values is: re-run / old four-step null / old five-step null. The seeds are the same as in the old four-step null. The null means and some p values differ slightly (cause UNVERIFIED; the fitted ARD rates differ in the sixth digit or later, which may change the replicates). The observed counts are equal in all rows.

| Pair | Type | Scope | Observed | Null mean | p | q |
|---|---|---|---:|---|---|---|
| phytoene_synthase x phytoene_desaturase | gain_gain | all_edges | 9 | 0.185 / 0.186 / 0.18 | 0.0004998 / 0.0004998 / 0.0004998 | 0.002 / 0.002 / 0.00333 |
| phytoene_synthase x phytoene_desaturase | gain_gain | internal_edges | 2 | 0.035 / 0.035 / 0.0315 | 0.001999 / 0.001999 / 0.001499 | 0.012 / 0.012 / 0.015 |
| phytoene_synthase x phytoene_desaturase | loss_loss | all_edges | 62 | 8.64 / 8.65 / 8.73 | 0.0004998 / 0.0004998 / 0.0004998 | 0.002 / 0.002 / 0.00333 |
| phytoene_synthase x phytoene_desaturase | loss_loss | internal_edges | 13 | 1.15 / 1.15 / 1.15 | 0.0004998 / 0.0004998 / 0.0004998 | 0.004 / 0.004 / 0.00666 |
| phytoene_synthase x lycopene_cyclase | gain_gain | all_edges | 9 | 0.208 / 0.214 / 0.202 | 0.0004998 / 0.0004998 / 0.0004998 | 0.002 / 0.002 / 0.00333 |
| phytoene_synthase x lycopene_cyclase | gain_gain | internal_edges | 1 | 0.047 / 0.047 / 0.0465 | 0.04598 / 0.04598 / 0.04548 | 0.184 / 0.184 / 0.303 |
| phytoene_synthase x lycopene_cyclase | loss_loss | all_edges | 68 | 8.21 / 8.22 / 8.11 | 0.0004998 / 0.0004998 / 0.0004998 | 0.002 / 0.002 / 0.00333 |
| phytoene_synthase x lycopene_cyclase | loss_loss | internal_edges | 16 | 1.13 / 1.13 / 1.07 | 0.0004998 / 0.0004998 / 0.0004998 | 0.004 / 0.004 / 0.00666 |
| phytoene_desaturase x lycopene_cyclase | gain_gain | all_edges | 8 | 0.206 / 0.208 / 0.169 | 0.0004998 / 0.0004998 / 0.0004998 | 0.002 / 0.002 / 0.00333 |
| phytoene_desaturase x lycopene_cyclase | gain_gain | internal_edges | 1 | 0.0415 / 0.041 / 0.033 | 0.03748 / 0.03698 / 0.03348 | 0.18 / 0.178 / 0.268 |
| phytoene_desaturase x lycopene_cyclase | loss_loss | all_edges | 69 | 9.65 / 9.63 / 9.7 | 0.0004998 / 0.0004998 / 0.0004998 | 0.002 / 0.002 / 0.00333 |
| phytoene_desaturase x lycopene_cyclase | loss_loss | internal_edges | 13 | 1.29 / 1.29 / 1.29 | 0.0004998 / 0.0004998 / 0.0004998 | 0.004 / 0.004 / 0.00666 |
| phytoene_synthase x cart | gain_gain | all_edges | 0 | 0.0725 / 0.0725 / 0.0685 | 1 / 1 / 1 | 1 / 1 / 1 |
| phytoene_synthase x cart | gain_gain | internal_edges | 0 | 0.017 / 0.017 / 0.015 | 1 / 1 / 1 | 1 / 1 / 1 |
| phytoene_synthase x cart | loss_loss | all_edges | 3 | 2.58 / 2.58 / 2.63 | 0.4303 / 0.4323 / 0.4198 | 0.939 / 0.943 / 1 |
| phytoene_synthase x cart | loss_loss | internal_edges | 0 | 0.353 / 0.354 / 0.35 | 1 / 1 / 1 | 1 / 1 / 1 |
| phytoene_desaturase x cart | gain_gain | all_edges | 0 | 0.067 / 0.0665 / 0.0545 | 1 / 1 / 1 | 1 / 1 / 1 |
| phytoene_desaturase x cart | gain_gain | internal_edges | 0 | 0.0115 / 0.0125 / 0.0095 | 1 / 1 / 1 | 1 / 1 / 1 |
| phytoene_desaturase x cart | loss_loss | all_edges | 6 | 3.42 / 3.4 / 3.35 | 0.2429 / 0.2414 / 0.2339 | 0.729 / 0.724 / 1 |
| phytoene_desaturase x cart | loss_loss | internal_edges | 0 | 0.456 / 0.452 / 0.469 | 1 / 1 / 1 | 1 / 1 / 1 |
| lycopene_cyclase x cart | gain_gain | all_edges | 0 | 0.0605 / 0.0595 / 0.058 | 1 / 1 / 1 | 1 / 1 / 1 |
| lycopene_cyclase x cart | gain_gain | internal_edges | 0 | 0.011 / 0.0115 / 0.0085 | 1 / 1 / 1 | 1 / 1 / 1 |
| lycopene_cyclase x cart | loss_loss | all_edges | 3 | 3.05 / 3.03 / 3.07 | 0.4773 / 0.4783 / 0.5007 | 0.955 / 0.957 / 1 |
| lycopene_cyclase x cart | loss_loss | internal_edges | 0 | 0.419 / 0.415 / 0.422 | 1 / 1 / 1 | 1 / 1 / 1 |

The re-run p equals the old four-step p exactly in 20 of 24 rows (6 pairs, gain and loss, all and internal edges). The largest difference in p is 0.0020. No p crosses 0.05 in either direction, and no core pair changes (all core all-edge and internal loss p stay at the floor 0.0005). Observed counts equal in all rows: True. The q values differ between the columns because each q is corrected over the tests of its own file.

## 5. Mentions of `ggpp_synthase` in the report

`grep -n ggpp reports/carotenoid/REPORT.md` finds 54 lines. Lines about gain and loss: 11 (one clause of the callout), 25 (section 1), 359 to 365, 369 to 385, 389, 399 to 404, 411 (section 6g), 417 to 422, 426, 438 to 447, 463, 491 (section 6h), 517, 534 and 573 (sections 8 and 9). The other lines (23, 41, 73, 182, 197, 198, 209 to 288) are about the cutoff, the placement and the heatmaps, not about gain or loss. This note does not change them. Line 573 is a command line of the build of the five-step calls table. It can stay as the record of the five-step run (the main session decides).

Numbers of `ggpp_synthase` gain and loss in sections 6g and 6h, all from `results/gainloss/carotenoid_noMicro_blasto_5steps/` and its null folder: present 1,540 and absent 69 of 1,609 tips; 0 gains; 60 losses (57 tip edges, 3 internal); 0 uncertain; 1,599 of 1,608 internal nodes present and 9 absent; root probability 0.9998; ER better by 0.4 AIC; loss rate 0.164 (ARD) and 0.167 (ER); 69 absent genus tips (Agaricomycetes 23 of 318, Pichiomycetes 16 of 66); 1,443 genomes without a placed protein; co-loss with the three core steps 4, 4, 3 (q 0.28, 0.46, 0.75) and with `cart` 0 (q 1.0); matched-null means 3.5, 4.0, 3.8 and 1.65 (p 0.44, 0.55, 0.68 and 1.0); matched-null present-tip mean 1,464 and as-specified 786; Pagel likelihood ratio 21.4, p 2.6e-4; BH correction over 40 tests; 10 pairs of five steps.

## 6. Old and new sentences

Each old text is copied from the current `reports/carotenoid/REPORT.md`. The build script asserts that each old string occurs exactly once. Each new number is read from the files named in this note by the same script (`analysis/pathway_census/bin/build_gainloss_rerun_note.py`).

### 6.1 Callout: re-check of 2026-11-28 (line 11)

| Old (current REPORT.md) | New |
|---|---|
| The heatmaps (section 6d) and the gain and loss figures (sections 6g and 6h) still use the old-tree target, and were not redrawn. | The heatmaps (section 6d) still use the old-tree target and were not redrawn. The gain and loss analysis (sections 6g and 6h) no longer uses `ggpp_synthase` (owner decision, 2026-11-29). It was re-run with the four carotenoid steps on the current epa-ng placement files, and the gains, losses, models and co-event counts equal the earlier four-step run (`results/gainloss/carotenoid_noMicro_blasto_4steps_v2/RUN.md`). |

### 6.2 Section 1, bullet on the fifth step (line 25)

| Old (current REPORT.md) | New |
|---|---|
| - **A fifth step, `ggpp_synthase`, shares no gains or losses with the other steps beyond chance.** It is present in 1,540 of 1,609 tips with data (96%), with 0 gains and 60 losses. Its co-loss with the three core steps (3 to 4 branches, all tip edges) has p 0.44 to 0.68 against a prevalence-matched null. The core result is unchanged: 62 to 69 shared losses against a null mean of 8 to 10 (section 6h). | - **`ggpp_synthase` is not used in the gain and loss analysis.** It is read as "family present" (owner decisions of 2026-11-28 and 2026-11-29), because its placement target is unstable on every tree tested (section 6f and the callout above). It was present in 1,540 of 1,609 tips with data (96%), so it had almost no information on gains (0 gains and 60 losses, 57 of them single tip edges). The earlier five-step run found no co-event with it beyond chance. **The core result of the four-step run:** 62 to 69 shared losses against a prevalence-matched null mean of 8.2 to 9.6 (section 6h). `cart` is within chance. |

### 6.3 Section 6g, first paragraph (line 359)

| Old (current REPORT.md) | New |
|---|---|
| Each of the five placed steps is a present or absent call per genus representative: the four carotenoid steps and `ggpp_synthase`, called by placement of hits of 150 bits or more in the GGPP synthase clade (section 6f). | Each of the four placed steps (`phytoene_synthase`, `phytoene_desaturase`, `lycopene_cyclase`, `cart`) is a present or absent call per genus representative, taken from the placement files of the epa-ng 0.999 re-placement (`results/step5/epa999/carotenoid/`). `ggpp_synthase` is not a step of this analysis (it is read as "family present"; section 6f). |
| Each step is reported under its better model by AIC (ARD for four steps, ER for `ggpp_synthase`). | Each step is reported under its better model by AIC (ARD for all four steps). |
| The five-step record is `results/gainloss/carotenoid_noMicro_blasto_5steps/RUN.md`; the four-step folder `carotenoid_noMicro_blasto/` is unchanged. | The record is `results/gainloss/carotenoid_noMicro_blasto_4steps_v2/RUN.md`. Its counts equal those of the earlier four-step folder `carotenoid_noMicro_blasto/`. |

### 6.4 Section 6g, ASTRAL clause (line 361)

| Old (current REPORT.md) | New |
|---|---|
|  the Mk likelihood is higher on FastTree for all four carotenoid steps (the ASTRAL comparison was not repeated with `ggpp_synthase`). |  the Mk likelihood is higher on FastTree for all four carotenoid steps. |

### 6.5 Figure 9 title and caption (the figure must be redrawn with four rings; not done in this task) (line 363)

| Old (current REPORT.md) | New |
|---|---|
| ![Figure 9. Presence of five steps on the genus tree.] | ![Figure 9. Presence of four steps on the genus tree.] |
| *Rings from inside: `phytoene_synthase`, `phytoene_desaturase`, `lycopene_cyclase`, `cart`, `ggpp_synthase` (placed, hits of 150 bits or more); blue is present, grey absent, orange no data. | *Rings from inside: `phytoene_synthase`, `phytoene_desaturase`, `lycopene_cyclase`, `cart`; blue is present, grey absent, orange no data. |
| that the first three rings agree closely, and that the fifth ring is nearly all present with absent tips mostly single or in Pichiomycetes and Agaricomycetes; it does not show | and that the first three rings agree closely; it does not show |

### 6.6 Figure 10 caption (line 369)

| Old (current REPORT.md) | New |
|---|---|
| "[lower AIC]" marks the better model of each step (ARD for the four carotenoid steps, ER for `ggpp_synthase` by 0.4 AIC units). | "[lower AIC]" marks the better model of each step (ARD for all four steps). |
|  For `ggpp_synthase` the figure shows 0 gains and 60 losses under both models, which is what a step present in 96% of tips gives.** | ** |

### 6.7 Section 6g count table: the `ggpp_synthase` row is deleted; the four other rows are unchanged (line 373)

| Old (current REPORT.md) | New |
|---|---|
| \| `phytoene_synthase` \| 737 / 872 \| 13 \| 85 \| 77 \| 11 / 2 \| 65 / 20 \|<br>\| `phytoene_desaturase` \| 687 / 922 \| 13 \| 117 \| 64 \| 9 / 4 \| 94 / 23 \|<br>\| `lycopene_cyclase` \| 683 / 926 \| 15 \| 103 \| 75 \| 13 / 2 \| 82 / 21 \|<br>\| `cart` \| 217 / 1,392 \| 5 \| 39 \| 17 \| 4 / 1 \| 34 / 5 \|<br>\| `ggpp_synthase` (ER) \| 1,540 / 69 \| 0 \| 60 \| 0 \| 0 / 0 \| 57 / 3 \| | \| `phytoene_synthase` \| 737 / 872 \| 13 \| 85 \| 77 \| 11 / 2 \| 65 / 20 \|<br>\| `phytoene_desaturase` \| 687 / 922 \| 13 \| 117 \| 64 \| 9 / 4 \| 94 / 23 \|<br>\| `lycopene_cyclase` \| 683 / 926 \| 15 \| 103 \| 75 \| 13 / 2 \| 82 / 21 \|<br>\| `cart` \| 217 / 1,392 \| 5 \| 39 \| 17 \| 4 / 1 \| 34 / 5 \| |

### 6.8 Section 6g table caption (line 379)

| Old (current REPORT.md) | New |
|---|---|
| *Better model by AIC per step (ARD for four steps, ER for `ggpp_synthase`), 0.8 rule, Blastocladiomycota root, 1,609 tips with data (`results/gainloss/carotenoid_noMicro_blasto_5steps/gainloss_counts.tsv`). ARD is better than ER for the four carotenoid steps by 53 to 154 AIC units. For `ggpp_synthase`, ER is better by 0.4 AIC units, so the two models are not distinguished, and both give 0 gains and 60 losses. The ARD gain rate of `ggpp_synthase` is 0 (at the boundary), and the loss rate is 0.164 under ARD and 0.167 under ER. The four carotenoid rows equal the four-step run.* | *Better model by AIC per step (ARD for all four steps), 0.8 rule, Blastocladiomycota root, 1,609 tips with data (`results/gainloss/carotenoid_noMicro_blasto_4steps_v2/gainloss_counts.tsv`). ARD is better than ER by 53 to 154 AIC units. The rows equal the earlier four-step run: all integer columns are equal, for both roots. The fitted rates differ in the sixth digit or later (`compare_vs_4steps.counts_compare.tsv`).* |

### 6.9 Section 6g, `ggpp_synthase` paragraph (line 381)

| Old (current REPORT.md) | New |
|---|---|
| **`ggpp_synthase` is present in 1,540 of 1,609 tips (96%), so it carries little information on gains.** Of 1,608 internal nodes, 1,599 are called present, 9 absent and 0 uncertain, and the root is called present (probability 0.9998). The 60 loss branches are 57 tip edges and 3 internal edges. The 3 internal edges are clades with every tip absent: 7 Pichiomycetes, 2 Pichiomycetes and 3 Agaricomycetes (`ggpp_synthase_absent_blocks.tsv`). Parsimony gives 60 changes and 0 or 1 gain. **An absent call is not a loss.** A missing placed hit can be a loss, a cutoff problem or a divergent protein (the fission-yeast GGPP synthase scores 22.6 bits on the HMM, section 6e). | **Why `ggpp_synthase` is not in this analysis.** Its placement target is unstable on all trees tested (the target clade of the best tree appears in 0 of 50 to 100 bootstrap trees; callout at the top), and the owner decided on 2026-11-29 to read it as "family present". It was also uninformative here: it was present in 1,540 of 1,609 tips (96%), with 0 gains and 60 losses, 57 of them on single tip edges. The five-step run that included it stays on disk as a record (`results/gainloss/carotenoid_noMicro_blasto_5steps/`) and is not used for any result of this report. The four carotenoid rows did not change when it was removed. |

### 6.10 Section 6g, three `ggpp_synthase` bullets (line 383)

| Old (current REPORT.md) | New |
|---|---|
| - **Absent tips by class (genus tips, `ggpp_synthase_absent_by_class.tsv`):** 69 of 1,609. Agaricomycetes 23 of 318, Pichiomycetes 16 of 66 (24%), Lecanoromycetes 4 of 164, Chytridiomycetes 3 of 35. 57 of the 69 are single tips surrounded by present tips. | (deleted. The absence tables stay in `results/gainloss/carotenoid_noMicro_blasto_5steps/ggpp_synthase_absent_*.tsv`. Section 6f keeps the 1,274 and 1,443 genomes without a call.) |
| - **Absent genomes by class (all 23,376 searched genomes, `ggpp_synthase_absent_by_class_all_genomes.tsv`):** 1,443 genomes have no placed protein. Pichiomycetes 516 of 2,929 (17.6%), Agaricomycetes 165 of 1,844 (8.9%), Saccharomycetes 159 of 2,560 (6.2%), no class label 140 of 177 (79%). **Two whole lineages are absent: Schizosaccharomycetes 67 of 67 and Wallemiomycetes 50 of 51 genomes.** These may be a cutoff or divergence effect and not a loss (UNVERIFIED; the same cause as for fission yeast was not tested). |  |
| - **Reading trap: 1,443 here and 1,274 in section 6f are both correct.** 1,274 genomes have no hit at 150 bits. 169 more have a candidate but no protein placed in the GGPP synthase clade. 1,274 + 169 = 1,443. |  |

### 6.11 Figure 11 caption (line 389)

| Old (current REPORT.md) | New |
|---|---|
| the BH q value over 40 tests (10 pairs by 4 event types). | the BH q value over 24 tests (6 pairs by 4 event types). |
| and that `ggpp_synthase` does not (co-loss q 0.28 to 1.0, no co-gain because it has no gain); it does not show that the null is right, because the draw ignores tree structure and the q values of the core pairs sit at the permutation floor (0.0005). | and that `cart` does not (co-loss q 0.053 to 0.74, no co-gain); it does not show that the null is right, because the draw ignores tree structure and the q values of the core pairs sit at the permutation floor (0.0004 with 10,000 permutations). |

### 6.12 Section 6g co-event table: the q of the desaturase and `cart` row changes (BH over 24 tests, not 40); the four `ggpp_synthase` rows are deleted (line 397)

| Old (current REPORT.md) | New |
|---|---|
| \| desaturase and `cart` \| 0 \| 6 (q 0.068) \| | \| desaturase and `cart` \| 0 \| 6 (q 0.0528) \| |
| \| synthase and `ggpp_synthase` \| 0 (no gain in `ggpp_synthase`) \| 4 (q 0.28) \|<br>\| desaturase and `ggpp_synthase` \| 0 \| 4 (q 0.46) \|<br>\| cyclase and `ggpp_synthase` \| 0 \| 3 (q 0.75) \|<br>\| `cart` and `ggpp_synthase` \| 0 \| 0 (q 1.0) \| | (four rows deleted) |

### 6.13 Section 6g, sentence under the co-event table (line 404)

| Old (current REPORT.md) | New |
|---|---|
|  The `ggpp_synthase` co-losses are 3 to 4 branches, all tip edges (single genome tips in Lecanoromycetes, Pezizomycetes, Pneumocystomycetes, Agaricomycetes and Sordariomycetes), which is what missing data in single genomes would give. | (deleted) |

### 6.14 Section 6g, Pagel bullet: remove the `ggpp_synthase` Pagel test (line 411)

| Old (current REPORT.md) | New |
|---|---|
|  **One Pagel test was run for `ggpp_synthase`: `phytoene_synthase` and `ggpp_synthase`, 1,609 tips, likelihood ratio 21.4 (4 df), p 2.6e-4 (AIC independent 1366.2, dependent 1352.8; 618 s; `pagel/pagel.phytoene_synthase__ggpp_synthase.tsv`).** It is not read as a link. With `ggpp_synthase` present in 96% of tips the dependent model has little to fit, and presence follows clade structure, so a small p is expected for any clustered trait (UNVERIFIED). The test of shared events is the one in section 6h (p 0.44). | (deleted) |

### 6.15 Section 6h, first paragraph (line 417)

| Old (current REPORT.md) | New |
|---|---|
| The full records are `results/gainloss/carotenoid_noMicro_blasto_5steps/RUN.md` (new primary, five steps), `results/gainloss/carotenoid_noMicro_blasto_5steps_null/` (simulation null) and | The full records are `results/gainloss/carotenoid_noMicro_blasto_4steps_v2/RUN.md` (new primary, four steps; the simulation null is in its `null/` folder) and |

### 6.16 Section 6h, null paragraph (line 419)

| Old (current REPORT.md) | New |
|---|---|
|  **The null is model-aware (a change from the four-step null, which used ARD for every step): each step is simulated and refitted under its own AIC-best model, ARD for the four carotenoid steps and ER for `ggpp_synthase`.** The reason is that the ARD gain rate of `ggpp_synthase` is 0, so an ARD simulation cannot produce a gain (`sim_params.tsv`). The four carotenoid steps keep ARD, and the null means for the core pairs equal the four-step run to within 0.1. |  Each step is simulated and refitted under ARD, which is its AIC-best model (`results/gainloss/carotenoid_noMicro_blasto_4steps_v2/null/sim_params.tsv`). This is the method of the earlier four-step null. |

### 6.17 Section 6h, reading trap on the as-specified null (line 421)

| Old (current REPORT.md) | New |
|---|---|
| With a stationary root the simulated steps have a mean of 28 to 179 present tips for the four carotenoid steps and 786 for `ggpp_synthase`, against 217 to 737 and 1,540 observed. | With a stationary root the simulated steps have a mean of 29 to 171 present tips, against 217 to 737 observed. (The as-specified variant was not re-run. These values are from `results/gainloss/carotenoid_noMicro_blasto_null/null_step_diagnostics.tsv`, which used the same calls and tree.) |

### 6.18 Section 6h, matched null: `ggpp_synthase` sentences (line 422)

| Old (current REPORT.md) | New |
|---|---|
|  **For `ggpp_synthase` the window allows at most 1,609 present tips, so the matched null's present-tip mean is 1,464 against 1,540 observed** (2.7 gains and 53 losses against 0 and 60 observed; `null_step_diagnostics.tsv`). The `ggpp_synthase` null is therefore not a close match of the observation. | (deleted) |

### 6.19 Figure 13 caption (line 426)

| Old (current REPORT.md) | New |
|---|---|
| for the 10 pairs of five steps. | for the 6 pairs of four steps. |
| while the `cart` and `ggpp_synthase` pairs lie inside it; | while the `cart` pairs lie inside it; |

### 6.20 Section 6h null table: values of the re-run null in `null/null_summary.tsv`; the three `ggpp_synthase` rows are deleted (line 428)

| Old (current REPORT.md) | New |
|---|---|
| \| Pair and event \| Observed all edges (internal) \| Null mean all edges (internal) \| p \|<br>\|---\|---:\|---:\|---:\|<br>\| synthase and desaturase, co-loss \| 62 (13) \| 8.7 (1.2) \| 0.0005 \|<br>\| synthase and cyclase, co-loss (fused gene) \| 68 (16) \| 8.2 (1.1) \| 0.0005 \|<br>\| desaturase and cyclase, co-loss \| 69 (13) \| 9.6 (1.3) \| 0.0005 \|<br>\| synthase and desaturase, co-gain \| 9 (2) \| 0.18 (0.03) \| 0.0005 (internal 0.0015, q 0.015) \|<br>\| synthase and cyclase, co-gain (fused gene) \| 9 (1) \| 0.20 (0.05) \| 0.0005 (internal 0.045, q 0.30) \|<br>\| desaturase and cyclase, co-gain \| 8 (1) \| 0.17 (0.03) \| 0.0005 (internal 0.033, q 0.27) \|<br>\| `cart` pairs, co-loss \| 3 to 6 (0) \| 2.6 to 3.4 (0.35 to 0.47) \| 0.23 to 0.50 \|<br>\| `cart` pairs, co-gain \| 0 (0) \| 0.05 to 0.07 \| 1.0 \|<br>\| `ggpp_synthase` with synthase, desaturase, cyclase, co-loss \| 4, 4, 3 (0) \| 3.5, 4.0, 3.8 (0.39, 0.45, 0.42) \| 0.44, 0.55, 0.68 \|<br>\| `ggpp_synthase` with `cart`, co-loss \| 0 (0) \| 1.65 (0.19) \| 1.0 \|<br>\| `ggpp_synthase` pairs, co-gain \| 0 (0) \| 0.01 to 0.03 \| 1.0 \| | \| Pair and event \| Observed all edges (internal) \| Null mean all edges (internal) \| p \|<br>\|---\|---:\|---:\|---:\|<br>\| synthase and desaturase, co-loss \| 62 (13) \| 8.6 (1.2) \| 0.0004998 \|<br>\| synthase and cyclase, co-loss (fused gene) \| 68 (16) \| 8.2 (1.1) \| 0.0004998 \|<br>\| desaturase and cyclase, co-loss \| 69 (13) \| 9.6 (1.3) \| 0.0004998 \|<br>\| synthase and desaturase, co-gain \| 9 (2) \| 0.18 (0.04) \| 0.0004998 (internal 0.001999, q 0.012) \|<br>\| synthase and cyclase, co-gain (fused gene) \| 9 (1) \| 0.21 (0.05) \| 0.0004998 (internal 0.04598, q 0.184) \|<br>\| desaturase and cyclase, co-gain \| 8 (1) \| 0.21 (0.04) \| 0.0004998 (internal 0.03748, q 0.18) \|<br>\| `cart` pairs, co-loss \| 3 to 6 (0) \| 2.6 to 3.4 (0.35 to 0.46) \| 0.24 to 0.48 \|<br>\| `cart` pairs, co-gain \| 0 (0) \| 0.06 to 0.07 \| 1.0 \| |

### 6.21 Section 6h table caption (line 442)

| Old (current REPORT.md) | New |
|---|---|
| (`results/gainloss/carotenoid_noMicro_blasto_5steps_null/null_summary.tsv`, variant `stationary_match0.1`). The q values are those of the file. The upper limit of the null's 95% interval is 17 to 19 for the core co-loss on all edges and 4 on internal edges, and 8 to 9 for the `ggpp_synthase` co-loss with the core steps. `ggpp_synthase` has no gain, so a co-gain with it cannot be tested.* | (`results/gainloss/carotenoid_noMicro_blasto_4steps_v2/null/null_summary.tsv`, variant `stationary_match0.1`). The q values are those of the file. The upper limit of the null's 95% interval is 17 to 19 for the core co-loss on all edges and 4 to 4 on internal edges.* |

### 6.22 Section 6h, `ggpp_synthase` bullet (line 447)

| Old (current REPORT.md) | New |
|---|---|
| - **`ggpp_synthase` shares no events with the other steps beyond chance.** It has 0 gains and 60 losses (section 6g). Its co-loss with synthase, desaturase and cyclase is 4, 4 and 3 branches against a matched-null mean of 3.5, 4.0 and 3.8 (p 0.44, 0.55, 0.68), and 0 with `cart` against 1.65 (p 1.0). Every shared branch is a tip edge, and 0 internal-edge co-losses are observed in any pair. The as-specified null gives p 0.028 to 0.048 (q 0.098 to 0.15) for the three core pairs, and that null is misspecified for this step (786 present tips against 1,540 observed). **The result adds nothing to the co-event pattern. It does not show that `ggpp_synthase` is retained independently of the other steps, because 57 of its 60 losses are single tip edges, which may be missing data (section 6g).** | (deleted. Section 6g explains why `ggpp_synthase` is not in the analysis.) |

### 6.23 Section 6h, core co-loss bullet: null means re-read from the re-run null (line 444)

| Old (current REPORT.md) | New |
|---|---|
| - **Core co-loss is more than chance on this tree.** 62 to 69 observed branches against a null mean of 8 to 10, and 13 to 16 internal-edge branches against about 1.1 to 1.3. | - **Core co-loss is more than chance on this tree.** 62 to 69 observed branches against a null mean of 8 to 10, and 13 to 16 internal-edge branches against about 1.1 to 1.3. |

### 6.24 Section 6h, three-run bullet (line 463)

| Old (current REPORT.md) | New |
|---|---|
| Runs A to C have four steps. The five-step run (B with `ggpp_synthase`) leaves the core, `cart` and root results unchanged (co-gain 9, 9, 8; co-loss 62, 68, 69; `cart` pairs within chance). | Runs A to C have four steps. A re-run of run B with the current epa-ng 0.999 placement files (`results/gainloss/carotenoid_noMicro_blasto_4steps_v2/`) gives the same counts, models and co-event counts as B (co-gain 9, 9, 8; co-loss 62, 68, 69; `cart` pairs within chance). |

### 6.25 Section 6h, last bullet (line 491)

| Old (current REPORT.md) | New |
|---|---|
| ; the BUSCO and ASTRAL runs with `ggpp_synthase` (they have four steps). | . |

### 6.26 Section 8, not-done bullet (line 517)

| Old (current REPORT.md) | New |
|---|---|
| a test of whether the whole-lineage `ggpp_synthase` absences (Schizosaccharomycetes, Wallemiomycetes) are a cutoff or divergence effect;  | (clause deleted: `ggpp_synthase` is not in the gain and loss analysis)  |

### 6.27 Section 9, file table (the five-step folder stays on disk as a record) (line 534)

| Old (current REPORT.md) | New |
|---|---|
| \| Five-step gain/loss \| `results/gainloss/carotenoid_noMicro_blasto_5steps/` (`RUN.md`, `gainloss_counts.tsv`, `co_events.tsv`, `ggpp_synthase_absent_*.tsv`, `pagel/`), null `results/gainloss/carotenoid_noMicro_blasto_5steps_null/`; code `bin/gainloss_null_models.R`, `bin/run_null_sim_models.R`, `bin/summarise_null_models.R`, `bin/ggpp_absence_analysis.R`, `slurm/gainloss_null_models.sbatch`, `tests/test_gainloss_null_models.py`; figures 9, 10, 11, 13 and 13b are made by the `fig{9,10,11,13}_*_5steps.R` scripts in `reports/carotenoid/figures/bin/` \| | \| Four-step gain/loss \| `results/gainloss/carotenoid_noMicro_blasto_4steps_v2/` (`RUN.md`, `gainloss_counts.tsv`, `co_events.tsv`, `compare_vs_4steps.*`, `null/`); inputs `results/step5/epa999/carotenoid/<tree>/assigned.PROVISIONAL.tsv`; code `bin/make_calls_table.py`, `bin/drop_phylum_calls.py`, `bin/prune_tree_tips.R`, `bin/run_gainloss_roots.R`, `bin/run_null_sim.R`, `bin/summarise_null.R`, `bin/compare_4steps_v2.py`, `slurm/gainloss_run_roots.sbatch`, `slurm/gainloss_null.sbatch`; figures 9, 10, 11, 13 and 13b must be redrawn with four steps (`fig{9,10,11,13}_*_nomicro.R` in `reports/carotenoid/figures/bin/`) \| |

## 7. Files

- Results: `analysis/pathway_census/results/gainloss/carotenoid_noMicro_blasto_4steps_v2/` (RUN.md, calls, counts, co-events, comparison tables, null).
- Scripts added: `analysis/pathway_census/bin/compare_4steps_v2.py`, `analysis/pathway_census/bin/build_gainloss_rerun_note.py`.

## 8. Not done and unverified

- Figures 9, 10, 11, 13 and 13b were not redrawn.
- The as-specified null, Pagel, and the BUSCO and ASTRAL runs were not repeated.
- The domains of the four carotenoid steps were not cut again from the current protein files (UNVERIFIED effect).
- Whether the five-step folder should stay in the report's file table is the main session's decision. Nothing was deleted.

