---
title: "Carotenoid gain and loss with ggpp_synthase restored: re-run and report wording"
subtitle: "Branch pathway-census-pigment-replace. PROVISIONAL. Owner rulings 2026-11-29 and 2026-11-30."
date: 2026-11-30
---

::: {.callout-important}
## Status and limits

- Labels: MEASURED = computed from files named here. UNVERIFIED = not tested. All results are PROVISIONAL.
- This note replaces the proposal of `2026-11-29-carotenoid-gainloss-rerun.md` (27 blocks that remove `ggpp_synthase`). **Do not apply those 27 blocks.** The owner reversed the decision: `ggpp_synthase` is "target" again.
- `reports/carotenoid/REPORT.md` was not edited. Section 3 gives old and new sentences. A script (`analysis/pathway_census/bin/build_gainloss_restore_note.py`) asserts that every old text occurs exactly once in the current report and checks the new numbers against the result files.
- Figures 9, 10, 11, 13 and 13b were not redrawn. Their numbers for `ggpp_synthase` still read 1,540 present and 60 losses.
- Pagel was not run (owner decision 2026-11-30). The as-specified (unmatched) null was not run. Only the prevalence-matched null (main reading) was run.
- Cause of several small differences is UNVERIFIED (section 2).
:::

## 1. What was run

Folder `analysis/pathway_census/results/gainloss/carotenoid_noMicro_blasto_5steps_v2/` (record: `RUN.md`; null in `..._5steps_v2_null/`). Method of `carotenoid_noMicro_blasto_5steps`: 1,613-tip tree, Blastocladiomycota root (Chytridiomycota second root), ARD and ER fitted per step with the model chosen by AIC, 0.8 rule, 10,000 permutations, prevalence-matched null with N = 2,000 (8 tasks of 250, seed 20261122 + 1000 x task), BH over the original 5-step family (40 tests). Inputs: the four carotenoid files of `results/step5/epa999/carotenoid/` and `results/step5/pigment_v2/ggpp_synthase/oldtree/assigned.PROVISIONAL.tsv` (21,958 genomes). Jobs: gain/loss 32599023, null 32599028 (array 1 to 8), absence tables 32599112, null summary 32600086. Pagel jobs were cancelled.

## 2. Comparison with the earlier five-step run (`wt_realdata`, 2026-11-23)

MEASURED; tables: `compare_vs_5steps.{calls_diff,counts_compare,co_events_compare,edge_events_compare,null_compare}.tsv`.

**Identical:**

- `tree.noMicrosporidia.nwk`, `dropped_tips.txt` and `tree.rooted.primary.nwk` (`cmp`).
- All 1,654 tips and all 5 steps of `calls.tsv` except 2 cells (below).
- The four carotenoid steps in `gainloss_counts.tsv`: all integer columns (present, absent, gains, losses, uncertain, same, edges, parsimony counts, best model) equal in 16 of 16 root/step/model rows. ARD is better than ER for all four steps. Gains / losses / uncertain (ARD, Blastocladiomycota root): synthase 13 / 85 / 77, desaturase 13 / 117 / 64, cyclase 15 / 103 / 75, `cart` 5 / 39 / 17.
- Core co-events under the primary root: co-gain 9, 9, 8; co-loss 62, 68, 69; `cart` pairs co-loss 3, 6, 3 and no co-gain. Permutation p 0.0001 and q 0.00053 for the core pairs (as before).
- Matched null: observed counts equal in 79 of 80 rows; the core co-loss and co-gain all-edge p and the internal co-loss p stay at the floor 0.0005.
- Internal node calls: 1,599 present, 9 absent, 0 uncertain of 1,608 for `ggpp_synthase` (root probability 0.9998).

**Changed:**

| Item | Earlier run | This run |
|---|---|---|
| `ggpp_synthase` tips that change (calls) | absent | present: F4132733 (*Albifimbria*, Sordariomycetes), F7CA19EC (*Grifola*, Agaricomycetes) |
| `ggpp_synthase` present / absent tips | 1,540 / 69 | 1,542 / 67 |
| `ggpp_synthase` losses (tip / internal edges) | 60 (57 / 3) | 58 (55 / 3); gains 0, uncertain 0 |
| `ggpp_synthase` AIC ER minus ARD (ER better by) | 0.4 | 0.5 |
| `ggpp_synthase` loss rate ARD / ER | 0.164 / 0.167 | 0.158 / 0.158 |
| `ggpp_synthase` ARD gain rate | 0 | 3.8e-8 (boundary) |
| Edges whose `ggpp_synthase` call changes | | 1228 (Sordariomycetes tip), 2691 (Agaricomycetes tip): loss to same |
| Edge 1250 (18 tips), `lycopene_cyclase` | `same` in `edge_events_primary.tsv` | `uncertain` (the earlier edge file had 74 uncertain cyclase edges, its own `gainloss_counts.tsv` says 75; the new file has 75; the 4-step run has 75) |
| Co-loss with `ggpp_synthase`, observed (permutation p / q) | synthase 4 (0.079 / 0.281), desaturase 4 (0.172 / 0.458), cyclase 3 (0.303 / 0.746), `cart` 0 | synthase 4 (0.071 / 0.254), desaturase 3 (0.355 / 0.785), cyclase 3 (0.284 / 0.758), `cart` 0 (1 / 1) |
| Matched null, co-loss with `ggpp_synthase`: null mean (p) | 3.47 (0.436), 4.02 (0.548), 3.77 (0.681), `cart` 1.65 (1) | 3.33 (0.414), 3.85 (0.705), 3.58 (0.663), `cart` 1.60 (1) |
| Matched null, `ggpp_synthase` present-tip / gains / losses mean | 1,464 / 2.7 / 52.9 | 1,470 / 2.5 / 50.6 (observed 1,542 / 0 / 58) |
| Matched null, internal co-gain p (synthase x cyclase; desaturase x cyclase) | 0.0455; 0.0335 | 0.0440; 0.0330 (q 0.303 to 0.293; 0.268 to 0.264) |
| Chytridiomycota root, desaturase x cyclase co-loss | 69 | 70 (second root only; cause UNVERIFIED) |
| Fitted rates of the four carotenoid steps | | differ by up to 0.73% (Chytridiomycota root; Blastocladiomycota root smaller); cause UNVERIFIED |
| Permutation `expected` and null means of core pairs | | differ in the third digit or later (eligible-edge counts of the cyclase pairs 1,606 to 1,604); cause UNVERIFIED (edge 1250) |

Reading: the core and `cart` results do not change. The `ggpp_synthase` co-loss with desaturase falls from 4 to 3 branches because one of the four shared branches (edge 1228, a Sordariomycetes tip) is no longer a `ggpp_synthase` loss. The four others are tip edges in Lecanoromycetes, Pezizomycetes, Pneumocystomycetes and Agaricomycetes.

**Genome ids (placement file).** Net +25 genomes (21,933 to 21,958 of 23,376) is 31 genome ids added and 6 ids dropped. The 6 dropped ids (F3547434, F6D07108, F8B45790, FE41F6C9, FE750E90, FF465DA3) are the 6 locustags that are in `results/search/carotenoid_full` and not in `ggpp_floor150_v2`. Six other locustags (F201F649, F317F9F5, F629B7B9, F7CB232C, FAD1592B, FB9275E9) are in `ggpp_floor150_v2` only; they are not in `species.parquet`. The report callout says "no genome lost". That holds for the count (23,376 searched in both sets) and not for the ids. Whether each pair is one genome under a new locustag was not tested (UNVERIFIED). None of the 6 dropped ids is a genus representative, so no tip changed from present to absent.

## 3. Old and new sentences for the report

Each old text occurs exactly once in the current `reports/carotenoid/REPORT.md` (asserted by the script). Blocks 1 and 2 are the stability-rule and flag wording for the top callout. Block 6 (section 6d) is for the record: nothing to apply there. In sections 6d, 6f, 6g and 6h the figures and tables that show `ggpp_synthase` are listed only where a number changes.

### Block 1. Top callout, re-check paragraph: the genome count and the stability rule

| Old (current REPORT.md, occurs once) | New |
|---|---|
| and genomes with a protein in the target went from 21,933 to 21,958 of 23,376 (no genome lost). | and the genomes with a protein in the target went from 21,933 to 21,958 of 23,376. This is a net change: 31 genome ids are new and 6 ids are missing from the new file (MEASURED, `ggpp_synthase/oldtree/assigned.PROVISIONAL.tsv` against `wt_realdata` `ggpp_synthase/assigned.PROVISIONAL.tsv`). The 6 missing ids (F3547434, F6D07108, F8B45790, FE41F6C9, FE750E90, FF465DA3) are the 6 locustags that are in `results/search/carotenoid_full` and not in `results/search/ggpp_floor150_v2`; 6 other locustags are the other way round. Whether each pair is one renamed genome was not tested (UNVERIFIED). The 6 new ids are not in `species.parquet`, so they have no class. |
| The target clade of the best tree appears in 0 of 100 trees for the old tree, 0 of 50 for the rebuilt tree and 0 of 100 for the larger tree (median Jaccard 0.70, 0.47 and 0.60). Pruning the 80 leaves that switch most often does not change this. So the instability was present before the rebuild. | The exact leaf set of the target clade of the best tree appears in 0 of 100 trees for the old tree, 0 of 50 for the rebuilt tree and 0 of 100 for the larger tree (median Jaccard 0.70, 0.47 and 0.60). A target region exists in 100 of 100 bootstrap trees for the old tree (target 50.7% of the leaves) and 100 of 100 for the larger tree (owner ruling, 2026-11-29; not recomputed here). On the rebuilt tree the target holds 90.4% of the leaves and the median Jaccard is 0.47 (flag). Pruning the 80 leaves that switch most often does not change the exact-leaf-set result. |
| The stability rule (owner ruling, 2026-11-28; the exclusivity term was not tested on these two steps): label a step "target" only if the target holds at most 90% of the tree's leaves, the target clade of the best tree appears in at least 80% of bootstrap trees, and at least 50% of the step's proteins are exclusive to the step (not also in the target of another step). The second term fails on all six `ggpp_synthase` and `omt_v2` trees. **Owner decision, 2026-11-28: read `ggpp_synthase` as "family present", not as a placed call.** | The stability rule (owner ruling, 2026-11-29, final): label a step "target" only if (a) the target holds at most 90% of the tree's leaves, (b) a target region exists in at least 80% of the bootstrap trees (not the exact leaf set), and (c) at least 50% of the step's proteins in the target are not in the target of another step. A median Jaccard of the leaf set below 0.5 is a separate flag and does not remove the label "target". The carotenoid steps stay "target" under this rule. Owner exceptions: `phytoene_synthase_v2` keeps "target" although (b) is 74 of 100; the `phytoene_synthase` and `lycopene_cyclase` pair and `cars` and `tsp3` keep "target" regardless of (c). **Owner decision, 2026-11-29: `ggpp_synthase` is "target" again on the old tree** (target 50.7% of the leaves; target region in 100 of 100 bootstrap trees; median Jaccard 0.70), and it returns to the gain and loss analysis (sections 6g and 6h). The rebuilt 50-replicate tree fails (a) (90.4%) and carries the Jaccard flag (0.47). The `omt_v2` trees are not covered here (melanin report). |
| The heatmaps (section 6d) and the gain and loss figures (sections 6g and 6h) still use the old-tree target, and were not redrawn. | The heatmaps (section 6d) use the placement of 2026-11-23 (21,933 genomes) and were not redrawn. The gain and loss analysis (sections 6g and 6h) was re-run with the current placement files (`ggpp_synthase`: old-tree re-placement, 21,958 genomes; the four other steps: epa-ng 0.999/10000) in `results/gainloss/carotenoid_noMicro_blasto_5steps_v2/`. Figures 9, 10, 11, 13 and 13b were not redrawn. |

### Block 2. Section 1, fifth-step bullet

| Old (current REPORT.md, occurs once) | New |
|---|---|
| It is present in 1,540 of 1,609 tips with data (96%), with 0 gains and 60 losses. Its co-loss with the three core steps (3 to 4 branches, all tip edges) has p 0.44 to 0.68 against a prevalence-matched null. The core result is unchanged: 62 to 69 shared losses against a null mean of 8 to 10 (section 6h). | It is present in 1,542 of 1,609 tips with data (96%), with 0 gains and 58 losses. Its co-loss with the three core steps (3 to 4 branches, all tip edges) has p 0.41 to 0.70 against a prevalence-matched null. The core result is unchanged: 62 to 69 shared losses against a null mean of 8 to 10 (section 6h). |

### Block 3. Section 6d

| Old (current REPORT.md, occurs once) | New |
|---|---|
| Saccharomycetes 94%, Pichiomycetes 82%. 1,274 genomes still have no hit at 150 bits. | No change in the text. With the 21,958-genome file the shares are Saccharomycetes 93.8% and Pichiomycetes 82.5% (rounded: 94% and 82%), and 1,274 genomes have no hit at 150 bits (MEASURED, `placed_vs_hits_new/by_class.tsv`). The figure was not redrawn; its `ggpp_synthase` column still shows the 21,933-genome file. This block is for the record only: do not apply it. |

### Block 4. Section 6f, Figure 15 caption and table (placement file with 21,958 genomes)

| Old (current REPORT.md, occurs once) | New |
|---|---|
| keeps almost every genome that has a 150-bit hit (21,933 of 22,102) | keeps almost every genome that has a 150-bit hit (21,958 of 22,102) |
| \| All \| 15,919 (68.1%) \| 22,102 (94.5%) \| 21,933 (93.8%) \| | \| All \| 15,919 (68.1%) \| 22,102 (94.5%) \| 21,958 (93.9%) \| |
| \| Saccharomycetes (2,560) \| 3.4% \| 96.7% \| 93.8% \| | \| Saccharomycetes (2,557) \| 3.4% \| 96.7% \| 93.8% \| |
| \| Pichiomycetes (2,929) \| 0.4% \| 82.5% \| 82.4% \| | \| Pichiomycetes (2,929) \| 0.4% \| 82.5% \| 82.5% \| |
| \| Agaricomycetes (1,844) \| 67.1% \| 91.3% \| 91.1% \| | \| Agaricomycetes (1,844) \| 67.1% \| 91.3% \| 91.3% \| |

### Block 5. Section 6f, score-band table

| Old (current REPORT.md, occurs once) | New |
|---|---|
| \| 150 to 200 \| 1,979 \| 2,558 \| 907 \|<br>\| 200 to 250 \| 1,577 \| 7,234 \| 1,419 \|<br>\| 250 to 300 \| 2,746 \| 5,617 \| 3,413 \|<br>\| 300 to 369.3 \| 2,060 \| 17 \| 28 \|<br>\| 369.3 to 450 \| 7,966 \| 5 \| 3 \|<br>\| 450 or more \| 14,915 \| 13 \| 22 \| | \| 150 to 200 \| 1,982 \| 2,556 \| 906 \|<br>\| 200 to 250 \| 1,581 \| 7,236 \| 1,413 \|<br>\| 250 to 300 \| 2,748 \| 5,617 \| 3,411 \|<br>\| 300 to 369.3 \| 2,065 \| 17 \| 23 \|<br>\| 369.3 to 450 \| 7,971 \| 3 \| 0 \|<br>\| 450 or more \| 14,949 \| 1 \| 0 \| |

### Block 6. Section 6f, bullets

| Old (current REPORT.md, occurs once) | New |
|---|---|
| The placement of all 52,479 candidates at 150 bits shows otherwise: 15,444 (29%) fall in the farnesyl synthase clade, with a median score of 243 bits. | The placement of all 52,479 candidates at 150 bits shows otherwise: 15,430 (29%) fall in the farnesyl synthase clade, with a median score of 243 bits. |
| Between 150 and 300 bits only 15 to 36% are (6,302 of 28,094 in the band); the rest are on the farnesyl side (15,409) or unassigned (5,739). | Between 150 and 300 bits only 15 to 36% are (6,311 of 27,450 in the band); the rest are on the farnesyl side (15,409) or unassigned (5,730). The old total "28,094" was wrong: the three bands of the old table add to 27,450 (6,302 + 15,409 + 5,739). |
| 169 genomes have a 150-bit hit and no protein in the clade (74 Saccharomycetes, 40 Sordariomycetes, 11 Lecanoromycetes, 9 Mucoromycetes). Most genomes with a farnesyl-side hit also have a target protein (6,679 of 6,818). | 144 genomes have a 150-bit hit and no protein in the clade (74 Saccharomycetes, 38 Sordariomycetes, 11 Lecanoromycetes, 8 Dipodascomycetes, 5 Eurotiomycetes, 8 in other classes). Most genomes with a farnesyl-side hit also have a target protein (6,678 of 6,807). |
| 14,659 of the 15,444 (95%) come from Sordariomycetes, Eurotiomycetes and Dothideomycetes. | 14,657 of the 15,430 (95%) come from Sordariomycetes, Eurotiomycetes and Dothideomycetes. |

### Block 7. Section 6g, first paragraph and the Figure 10 caption

| Old (current REPORT.md, occurs once) | New |
|---|---|
| The five-step record is `results/gainloss/carotenoid_noMicro_blasto_5steps/RUN.md`; the four-step folder `carotenoid_noMicro_blasto/` is unchanged. | The five-step record is `results/gainloss/carotenoid_noMicro_blasto_5steps_v2/RUN.md` (the run of 2026-11-23, `carotenoid_noMicro_blasto_5steps/`, is unchanged); the four-step folder `carotenoid_noMicro_blasto/` is unchanged. |
| (ARD for the four carotenoid steps, ER for `ggpp_synthase` by 0.4 AIC units) | (ARD for the four carotenoid steps, ER for `ggpp_synthase` by 0.5 AIC units) |
| For `ggpp_synthase` the figure shows 0 gains and 60 losses under both models, which is what a step present in 96% of tips gives.** | For `ggpp_synthase` the figure shows 0 gains and 58 losses under both models, which is what a step present in 96% of tips gives.** |

### Block 8. Section 6g, count table and its caption

| Old (current REPORT.md, occurs once) | New |
|---|---|
| \| `ggpp_synthase` (ER) \| 1,540 / 69 \| 0 \| 60 \| 0 \| 0 / 0 \| 57 / 3 \| | \| `ggpp_synthase` (ER) \| 1,542 / 67 \| 0 \| 58 \| 0 \| 0 / 0 \| 55 / 3 \| |
| (`results/gainloss/carotenoid_noMicro_blasto_5steps/gainloss_counts.tsv`) | (`results/gainloss/carotenoid_noMicro_blasto_5steps_v2/gainloss_counts.tsv`) |
| For `ggpp_synthase`, ER is better by 0.4 AIC units, so the two models are not distinguished, and both give 0 gains and 60 losses. The ARD gain rate of `ggpp_synthase` is 0 (at the boundary), and the loss rate is 0.164 under ARD and 0.167 under ER. The four carotenoid rows equal the four-step run. | For `ggpp_synthase`, ER is better by 0.5 AIC units, so the two models are not distinguished, and both give 0 gains and 58 losses. The ARD gain rate of `ggpp_synthase` is 0 (4e-8, at the boundary), and the loss rate is 0.158 under ARD and 0.158 under ER. The four carotenoid rows equal the four-step run and the earlier five-step run in every integer column. |

### Block 9. Section 6g, `ggpp_synthase` paragraph and bullets

| Old (current REPORT.md, occurs once) | New |
|---|---|
| **`ggpp_synthase` is present in 1,540 of 1,609 tips (96%), so it carries little information on gains.** | **`ggpp_synthase` is present in 1,542 of 1,609 tips (96%), so it carries little information on gains.** |
| The 60 loss branches are 57 tip edges and 3 internal edges. | The 58 loss branches are 55 tip edges and 3 internal edges. |
| Parsimony gives 60 changes and 0 or 1 gain. | Parsimony gives 58 changes and 0 or 1 gain. |
| 69 of 1,609. Agaricomycetes 23 of 318, Pichiomycetes 16 of 66 (24%), Lecanoromycetes 4 of 164, Chytridiomycetes 3 of 35. 57 of the 69 are single tips surrounded by present tips. | 67 of 1,609. Agaricomycetes 22 of 318, Pichiomycetes 16 of 66 (24%), Lecanoromycetes 4 of 164, Chytridiomycetes 3 of 35. 55 of the 67 are single tips surrounded by present tips. |
| 1,443 genomes have no placed protein. Pichiomycetes 516 of 2,929 (17.6%), Agaricomycetes 165 of 1,844 (8.9%), Saccharomycetes 159 of 2,560 (6.2%), no class label 140 of 177 (79%). | 1,418 genomes have no placed protein. Pichiomycetes 513 of 2,929 (17.5%), Agaricomycetes 161 of 1,844 (8.7%), Saccharomycetes 159 of 2,557 (6.2%), no class label 140 of 183 (77%; 6 of the 183 are the new locustags of the 6 swapped genomes, see the top callout). |
| **Reading trap: 1,443 here and 1,274 in section 6f are both correct.** 1,274 genomes have no hit at 150 bits. 169 more have a candidate but no protein placed in the GGPP synthase clade. 1,274 + 169 = 1,443. | **Reading trap: 1,418 here and 1,274 in section 6f are both correct.** 1,274 genomes have no hit at 150 bits. 144 more have a candidate but no protein placed in the GGPP synthase clade. 1,274 + 144 = 1,418. |

### Block 10. Section 6g, Figure 11 caption, co-event table and the sentence under it

| Old (current REPORT.md, occurs once) | New |
|---|---|
| (co-loss q 0.28 to 1.0, no co-gain because it has no gain) | (co-loss q 0.25 to 1.0, no co-gain because it has no gain) |
| \| synthase and `ggpp_synthase` \| 0 (no gain in `ggpp_synthase`) \| 4 (q 0.28) \|<br>\| desaturase and `ggpp_synthase` \| 0 \| 4 (q 0.46) \|<br>\| cyclase and `ggpp_synthase` \| 0 \| 3 (q 0.75) \| | \| synthase and `ggpp_synthase` \| 0 (no gain in `ggpp_synthase`) \| 4 (q 0.25) \|<br>\| desaturase and `ggpp_synthase` \| 0 \| 3 (q 0.79) \|<br>\| cyclase and `ggpp_synthase` \| 0 \| 3 (q 0.76) \| |
| (single genome tips in Lecanoromycetes, Pezizomycetes, Pneumocystomycetes, Agaricomycetes and Sordariomycetes) | (single genome tips in Lecanoromycetes, Pezizomycetes, Pneumocystomycetes and Agaricomycetes) |

### Block 11. Section 6g, Pagel bullet (Pagel was not re-run; owner decision 2026-11-30)

| Old (current REPORT.md, occurs once) | New |
|---|---|
| **One Pagel test was run for `ggpp_synthase`: `phytoene_synthase` and `ggpp_synthase`, 1,609 tips, | **One Pagel test was run for `ggpp_synthase` on the calls of 2026-11-23 (1,540 present tips; the calls now differ at 2 tips and the test was not repeated, owner decision 2026-11-30): `phytoene_synthase` and `ggpp_synthase`, 1,609 tips, |

### Block 12. Section 6h, record paths and the matched-null reading trap

| Old (current REPORT.md, occurs once) | New |
|---|---|
| The full records are `results/gainloss/carotenoid_noMicro_blasto_5steps/RUN.md` (new primary, five steps), `results/gainloss/carotenoid_noMicro_blasto_5steps_null/` (simulation null) and | The full records are `results/gainloss/carotenoid_noMicro_blasto_5steps_v2/RUN.md` (new primary, five steps, current placement files), `results/gainloss/carotenoid_noMicro_blasto_5steps_v2_null/` (simulation null) and |
| so the matched null's present-tip mean is 1,464 against 1,540 observed** (2.7 gains and 53 losses against 0 and 60 observed; `null_step_diagnostics.tsv`). | so the matched null's present-tip mean is 1,470 against 1,542 observed** (2.5 gains and 51 losses against 0 and 58 observed; `null_step_diagnostics.tsv`). |
| With a stationary root the simulated steps have a mean of 28 to 179 present tips for the four carotenoid steps and 786 for `ggpp_synthase`, against 217 to 737 and 1,540 observed. | With a stationary root the simulated steps have a mean of 28 to 179 present tips for the four carotenoid steps and 786 for `ggpp_synthase`, against 217 to 737 and 1,542 observed. (The as-specified null was not re-run on the 1,542-present calls; these means are from the run of 2026-11-23 and are not expected to move by more than a few tips, UNVERIFIED.) |

### Block 13. Section 6h, null table

| Old (current REPORT.md, occurs once) | New |
|---|---|
| \| synthase and desaturase, co-loss \| 62 (13) \| 8.7 (1.2) \| 0.0005 \| | \| synthase and desaturase, co-loss \| 62 (13) \| 8.8 (1.2) \| 0.0005 \| |
| \| desaturase and cyclase, co-loss \| 69 (13) \| 9.6 (1.3) \| 0.0005 \| | \| desaturase and cyclase, co-loss \| 69 (13) \| 9.7 (1.3) \| 0.0005 \| |
| \| synthase and cyclase, co-gain (fused gene) \| 9 (1) \| 0.20 (0.05) \| 0.0005 (internal 0.045, q 0.30) \| | \| synthase and cyclase, co-gain (fused gene) \| 9 (1) \| 0.19 (0.05) \| 0.0005 (internal 0.044, q 0.29) \| |
| \| desaturase and cyclase, co-gain \| 8 (1) \| 0.17 (0.03) \| 0.0005 (internal 0.033, q 0.27) \| | \| desaturase and cyclase, co-gain \| 8 (1) \| 0.17 (0.03) \| 0.0005 (internal 0.033, q 0.26) \| |
| \| `cart` pairs, co-loss \| 3 to 6 (0) \| 2.6 to 3.4 (0.35 to 0.47) \| 0.23 to 0.50 \| | \| `cart` pairs, co-loss \| 3 to 6 (0) \| 2.6 to 3.3 (0.35 to 0.46) \| 0.23 to 0.50 \| |
| \| `ggpp_synthase` with synthase, desaturase, cyclase, co-loss \| 4, 4, 3 (0) \| 3.5, 4.0, 3.8 (0.39, 0.45, 0.42) \| 0.44, 0.55, 0.68 \| | \| `ggpp_synthase` with synthase, desaturase, cyclase, co-loss \| 4, 3, 3 (0) \| 3.3, 3.8, 3.6 (0.38, 0.43, 0.40) \| 0.41, 0.70, 0.66 \| |
| \| `ggpp_synthase` with `cart`, co-loss \| 0 (0) \| 1.65 (0.19) \| 1.0 \| | \| `ggpp_synthase` with `cart`, co-loss \| 0 (0) \| 1.60 (0.19) \| 1.0 \| |
| (`results/gainloss/carotenoid_noMicro_blasto_5steps_null/null_summary.tsv`, variant `stationary_match0.1`) | (`results/gainloss/carotenoid_noMicro_blasto_5steps_v2_null/null_summary.tsv`, variant `stationary_match0.1`) |
| The upper limit of the null's 95% interval is 17 to 19 for the core co-loss on all edges and 4 on internal edges, and 8 to 9 for the `ggpp_synthase` co-loss with the core steps. | The upper limit of the null's 95% interval is 17 to 19 for the core co-loss on all edges and 4 on internal edges, and 8 to 9 for the `ggpp_synthase` co-loss with the core steps (unchanged). |

### Block 14. Section 6h, bullets

| Old (current REPORT.md, occurs once) | New |
|---|---|
| the single internal branch for each cyclase pair is within chance after correction (q 0.27 to 0.30) | the single internal branch for each cyclase pair is within chance after correction (q 0.26 to 0.29) |
| It has 0 gains and 60 losses (section 6g). Its co-loss with synthase, desaturase and cyclase is 4, 4 and 3 branches against a matched-null mean of 3.5, 4.0 and 3.8 (p 0.44, 0.55, 0.68), and 0 with `cart` against 1.65 (p 1.0). | It has 0 gains and 58 losses (section 6g). Its co-loss with synthase, desaturase and cyclase is 4, 3 and 3 branches against a matched-null mean of 3.3, 3.8 and 3.6 (p 0.41, 0.70, 0.66), and 0 with `cart` against 1.60 (p 1.0). |
| The as-specified null gives p 0.028 to 0.048 (q 0.098 to 0.15) for the three core pairs, and that null is misspecified for this step (786 present tips against 1,540 observed). | The as-specified null of 2026-11-23 (not re-run on the current calls) gave p 0.028 to 0.048 (q 0.098 to 0.15) for the three core pairs, and that null is misspecified for this step (786 present tips against 1,540 observed). |
| because 57 of its 60 losses are single tip edges | because 55 of its 58 losses are single tip edges |

### Block 15. Section 9, file table and build command

| Old (current REPORT.md, occurs once) | New |
|---|---|
| \| Five-step gain/loss \| `results/gainloss/carotenoid_noMicro_blasto_5steps/` (`RUN.md`, `gainloss_counts.tsv`, `co_events.tsv`, `ggpp_synthase_absent_*.tsv`, `pagel/`), null `results/gainloss/carotenoid_noMicro_blasto_5steps_null/`; | \| Five-step gain/loss \| `results/gainloss/carotenoid_noMicro_blasto_5steps_v2/` (`RUN.md`, `gainloss_counts.tsv`, `co_events.tsv`, `ggpp_synthase_absent_*.tsv`, `compare_vs_5steps.*`; no Pagel), null `results/gainloss/carotenoid_noMicro_blasto_5steps_v2_null/` (run of 2026-11-23: `carotenoid_noMicro_blasto_5steps/` with `pagel/`, null `..._5steps_null/`); |
|   --placed ggpp_synthase=$R/step5/carotenoid/ggpp_synthase/assigned.PROVISIONAL.tsv \<br>  --placed phytoene_synthase=$R/step5/carotenoid/phytoene_synthase_v2/assigned.PROVISIONAL.tsv \<br>  --placed lycopene_cyclase=$R/step5/carotenoid/lycopene_cyclase_v2/assigned.PROVISIONAL.tsv \<br>  --placed phytoene_desaturase=$R/step5/carotenoid/phytoene_desaturase/assigned.PROVISIONAL.tsv \ |   --placed ggpp_synthase=$R/step5/pigment_v2/ggpp_synthase/oldtree/assigned.PROVISIONAL.tsv \<br>  --placed phytoene_synthase=$R/step5/epa999/carotenoid/phytoene_synthase_v2/assigned.PROVISIONAL.tsv \<br>  --placed lycopene_cyclase=$R/step5/epa999/carotenoid/lycopene_cyclase_v2/assigned.PROVISIONAL.tsv \<br>  --placed phytoene_desaturase=$R/step5/epa999/carotenoid/phytoene_desaturase/assigned.PROVISIONAL.tsv \ |
