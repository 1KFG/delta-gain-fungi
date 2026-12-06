---
title: "Metal and siderophore steps across 23,376 fungal genomes"
subtitle: "Placed calls for seven steps, presence by class, and gain and loss on the genus tree. PROVISIONAL."
date: 2026-11-29
date-modified: today
author: "Stajich Lab"
toc-depth: 3
---

<!-- DRAFT for the main session to install as analysis/pathway_census/reports/metals/REPORT.md. Paths are relative to analysis/pathway_census/. -->

::: {.callout-important}
## What this is, and where it stops being reliable

- This is a working analysis. Nothing here was tested at the bench. The pathway files have `verified: false`. All calls are PROVISIONAL.
- **A "placed call" means: at least one protein of the genome sits in a tree region ("target") that is bounded by labelled reference leaves. It is not an ortholog call, not a transport or product call.** The region is a property of one sampled tree (160 to 330 leaves), not a biological estimate.
- A step counts as placed only when its label is `target` under the owner's stability rule (2026-11-29). A step has a target if and only if (a) the target holds 90% or less of the leaves of the tree, (b) the best-tree target exists in 80% or more of the 100 NNI bootstrap trees, and (c) 50% or more of the step's proteins in the target are not in the target of another step. `pca1_cd_atpase` and `laccase_abr2` keep `target` by owner ruling.
- **Fet3 hits near ABR1 do not count as MCO-ABR1 type (owner ruling 2026-11-29).** The 254 `mco_abr1` proteins that are labelled assigned and also have a `ferroxidase_fet3` candidate row are removed from the `mco_abr1` call in every number of this report. They are listed in `results/calls_ros_metal/mco_abr1_fet3_dual_removed.tsv` (254 rows, with protein id, genome and support). Section 3 gives the effect.
- `ccs1` stays in this report (owner decision 2026-11-29). The ROS report notes that `sod_cuzn` depends on it and does not repeat its numbers.
- Steps labelled `family present` (`cu_atpase_p1b`, `nrps_ferrichrome_type`, `ferroxidase_fet3`, `ferric_reductase`) are shown as hit only. They are not used in gain and loss. Rows labelled RECORD ONLY are not used.
- The bootstrap is NNI only (100 replicates). The trees have no outgroup. Alignments use `clipkit gappy -g 0.9` (smart-gap for NRPS). These are owner-accepted deviations from the melanin method.
- The denominator is 23,376 searched genomes. 987 genomes of the genome table (24,363) have no protein file. They are never counted as absent. They are listed per class in `results/calls_ros_metal/presence_by_class_metals.tsv` (column `n_no_protein_file`).
- An absent call is not a loss. Most gain and loss events below are on tip edges, where one genome stands for a genus. **Gain and loss for `laccase_abr2` rests on 7 present tips and for `nrps_coprinoferrin_type` on 107; read these two as weak.**
- The three MCO steps (`laccase_abr2`, `mco_abr1`, `laccase_diphenol`) are melanin-pathway steps. They are placed here on the MCO tree that also holds `ferroxidase_fet3`, so they sit in this report. The melanin gain/loss report used an older placement of two of them (section 6).
:::

::: {.callout-warning}
## Reading trap: `laccase_abr2` has 7 present tips here and 98 in the melanin report

Both numbers are measured and both are correct for their own placement. They are not comparable. The melanin gain/loss report used the older placement run on the melanin tree: 98 present tips and 39 losses. This report uses the rebuilt MCO tree (`mco2_joint`, 330 leaves): the target has 5 leaves and the step has 7 present tips in the 1,609 tips with data (1,125 genomes of 23,376). The rebuilt target holds 1,151 of 9,631 rows (12.0%). The two placements define different regions of the tree. Do not read the drop from 98 to 7 as a change in the biology. Use the number from the report that matches the placement you cite. `mco_abr1` is different: the melanin report has 84 present tips and this report has 66, and the cause is the Fet3 ruling above, not the tree (section 3).
:::

::: {.callout-note}
## Update 2026-12-05: BUSCO sensitivity and the laccase call

- BUSCO ≥90 (1,282 tips): 0 of 60 co-event tests have q below 0.05 (minimum p 0.024). Run `results/gainloss/metals_busco90`, null `metals_busco90_null`.
- The owner chose the Run 2 family-search tree as the single laccase call (2026-12-05). `laccase_abr2` here (7 present tips, ER model) is therefore superseded. Its metals result is not comparable with the Run 2 result (283 present tips of 1,609, melanin report). Re-running this report on Run 2 is not done.
:::

## 1. Findings

- **Seven metal-related steps have a stable target: `ccs1`, `pca1_cd_atpase`, `nrps_fusarinine_type`, `nrps_coprinoferrin_type`, `laccase_abr2`, `mco_abr1` and `laccase_diphenol`.** The number of genomes (of 23,376) with a placed call is 19,444 (83.2%), 13,234 (56.6%), 8,068 (34.5%), 674 (2.9%), 1,125 (4.8%), 1,645 (7.0%) and 215 (0.9%). `mco_abr1` is counted without the 254 Fet3 dual-hit proteins (1,895 genomes with them). At least one of the seven is present in 20,970 genomes (89.7%; 20,972 with the dual-hit proteins).
- **The siderophore steps are lineage-specific.** All 8,068 `nrps_fusarinine_type` genomes are Ascomycota. All 674 `nrps_coprinoferrin_type` genomes are in Agaricomycetes (674 of 1,844, 36.6%). The two are never in the same genome (0 genomes with both).
- **The MCO steps are small clades.** `laccase_abr2` is in 1,125 genomes from 13 genera (Aspergillus 606, Penicillium 399, Talaromyces 100). `laccase_diphenol` is in 215 genomes, all genus Cryptococcus (Tremellomycetes, 38.7% of 556). Counts come from `genome_calls.tsv.zst` and the taxonomy table.
- **Four steps are hit only.** The HMM hit is in 22,875 (`cu_atpase_p1b`, 97.9%), 23,034 (`ferric_reductase`, 98.5%), 20,672 (`ferroxidase_fet3`, 88.4%) and 13,388 (`nrps_ferrichrome_type`, 57.3%) genomes. A hit means "family present". It does not separate lineages.
- **Gain and loss: four of six modelled steps have 0 or 1 gain and 32 to 107 losses.** Under the model with the lower AIC, `ccs1` has 1 gain and 96 losses, `nrps_fusarinine_type` 0 and 107, `nrps_coprinoferrin_type` 0 and 32, `mco_abr1` 1 and 45. `pca1_cd_atpase` has 44 gains and 96 losses with 197 uncertain branches. `laccase_abr2` has 4 gains and 0 losses on 7 present tips (section 5).
- **No shared event passes the tree-aware null.** None of the 60 pair-by-type tests has q below 0.05 (smallest p 0.046, q 1.0; internal edges: 0 of 60). The largest observed co-loss is `pca1_cd_atpase` with `nrps_fusarinine_type` (14 branches against a null mean of 10.95, p 0.24). The tree-blind permutation test would call 3 pairs significant (q 0.0016 to 0.0099); the tree-aware null does not (section 5.3). These numbers are for `mco_abr1` without the 254 Fet3 dual-hit proteins (the owner ruling above); the rerun changed the null p of 5 of the 40 tests that do not involve `mco_abr1` by at most 0.009 and none of their observed counts.

## 2. Step labels and the reasons

Rows of `results/step5/ros_metal/step_labels.tsv` with status "carried forward". NNI bootstrap, 100 replicates.

| Step | Tree (leaves) | Label | Target leaves of tree leaves (fraction) | Bootstrap trees with a target | Exclusive share | Median Jaccard | Reason |
|---|---|---|---|---:|---:|---:|---|
| `ccs1` | `sod2_joint` (315) | target | 143 of 315 (0.454) | 98 | 1.000 | 0.99 | passes the rule |
| `pca1_cd_atpase` | `p1b2_joint` (305) | target | 106 of 305 (0.348) | 100 | 0.949 | 0.99 | passes the rule; owner ruling also keeps it |
| `nrps_fusarinine_type` | `nrps2_joint` (160) | target | 7 of 160 (0.044) | 100 | 1.000 | 1.00 | passes the rule |
| `nrps_coprinoferrin_type` | `nrps2_joint` (160) | target | 15 of 160 (0.094) | 100 | 1.000 | 0.67 | passes the rule; lowest Jaccard of the placed steps |
| `laccase_abr2` | `mco2_joint` (330) | target | 5 of 330 (0.015) | 100 | 1.000 | 0.71 | passes the rule; owner ruling keeps it |
| `mco_abr1` | `mco2_joint` (330) | target | 41 of 330 (0.124) | 100 | 0.865 | 0.98 | passes the rule |
| `laccase_diphenol` | `mco2_joint` (330) | target | 4 of 330 (0.012) | 100 | 1.000 | 1.00 | passes the rule |
| `cu_atpase_p1b` | `p1b2_joint` (305) | family present | 304 of 305 (0.997) | 100 | 0.976 | 1.00 | target holds more than 90% of leaves |
| `nrps_ferrichrome_type` | `nrps2_joint` (160) | family present | none in the best tree | 15 (below 80) | 1.000 | n/a | no stable target |
| `ferroxidase_fet3` | `mco2_joint` (330) | family present | none in the best tree | 14 (below 80) | 0.993 | n/a | no stable target |
| `ferric_reductase` | `nox07_joint` (326) | family present | none in the best tree | 16 (below 80) | 0.989 | n/a | no stable target |

*The Jaccard column is the median overlap of the target leaf set in the bootstrap trees with the best-tree target. No step carries the Jaccard flag. Targets of 4 to 7 leaves (`laccase_diphenol`, `laccase_abr2`, `nrps_fusarinine_type`) are small regions of sampled leaves; they are not ortholog sets.*

Rows with status RECORD ONLY (the 0.5-identity MCO tree `mco_joint`, the 0.7 tree of the first extraction `mco07_joint`, `p1b_joint`, `nrps_joint`, `nox2_joint`, `nox_joint` and the old SOD trees) are not used.

**Reading trap: `cu_atpase_p1b` is "family present" because its target is almost the whole tree, not because it has no clade.** The rule requires 90% or less of the leaves. The label does not say the step is absent or unreliable.

## 3. Per-genome calls by step

Source: `results/calls_ros_metal/step_use.tsv`, `genome_calls.tsv.zst`. Percent is of 23,376 searched genomes.

| Step | Use | Rows | Rows in target | Genomes with a call (percent) |
|---|---|---:|---:|---:|
| `ccs1` | placed | 19,984 | 19,984 | 19,444 (83.2%) |
| `pca1_cd_atpase` | placed | 21,516 | 20,458 | 13,234 (56.6%) |
| `nrps_fusarinine_type` | placed | 8,845 | 8,845 | 8,068 (34.5%) |
| `nrps_coprinoferrin_type` | placed | 687 | 687 | 674 (2.9%) |
| `laccase_abr2` | placed | 9,631 | 1,151 | 1,125 (4.8%) |
| `mco_abr1` (without Fet3 dual-hit proteins) | placed | 1,664 | 1,661 | 1,645 (7.0%) |
| `laccase_diphenol` | placed | 402 | 402 | 215 (0.9%) |
| `cu_atpase_p1b` | family present, hit only | 46,534 | not placed | 22,875 (97.9%) with a hit |
| `ferric_reductase` | family present, hit only | 229,497 | not placed | 23,034 (98.5%) with a hit |
| `ferroxidase_fet3` | family present, hit only | 35,539 | not placed | 20,672 (88.4%) with a hit |
| `nrps_ferrichrome_type` | family present, hit only | 24,645 | not placed | 13,388 (57.3%) with a hit |

*Row counts of hit-only steps come from the notes `2026-11-28-ros-metal-rebuilt-trees-and-sod-floor-140.md`; the genome counts come from the search candidates. The placed counts equal the notes (checked by the table-building script).*

**The 15 `laccase_abr2` rows that were not placed** are counted in the 9,631 rows. They are not in the target, so they add no genome. Cause: their protein files were rewritten after the search (`results/step5/ros_metal/mco2_joint/laccase_abr2_not_placed.tsv`).

**Owner ruling on Fet3 hits near ABR1, and how it was applied (ruling of 2026-11-29).** On the rebuilt MCO tree 395 of 35,539 Fet3 hits (1.1%) lie in the `mco_abr1` target: 254 also hit the `mco_abr1` HMM and 141 hit only the Fet3 HMM (`mco2_joint/joint_report/hit_pattern_vs_target.tsv`). The 141 Fet3-only proteins were never in the `mco_abr1` call. **The 254 dual-hit proteins are now removed from the `mco_abr1` call.** `bin/ros_metal_calls.py` does this by default (option `--keep-fet3-dual` restores the old rule). The rule: a protein is removed if it is labelled assigned in `assigned.mco_abr1.PROVISIONAL.tsv` and has a `ferroxidase_fet3` row in the search candidates. The record file `results/calls_ros_metal/mco_abr1_fet3_dual_removed.tsv` lists the 254 proteins. Measured effect (all numbers MEASURED): assigned rows 1,915 to 1,661; genomes with a call 1,895 to 1,645 (250 genomes had a call only through dual-hit proteins); present genus-representative tips 84 to 66 (18 tips become absent); the 66 present tips are all among the 1,609 tips with data (84 before). The `mco_abr1` gain and loss counts change from 1 gain, 44 losses and 116 uncertain branches to 1, 45 and 106 (ARD, Blastocladiomycota root; section 5.2). The earlier one-step sensitivity run (`results/gainloss/metals_sens_mco_abr1_no_fet3/`) gave the same counts and is superseded by the main run. No `laccase_abr2` protein has a Fet3 hit (0 of 1,151).

## 4. Presence by class

`results/calls_ros_metal/presence_by_class_metals.tsv` has one row per class with 25 or more searched genomes (27 classes), in the order phylum by size, subphylum, class. Each cell has the count and the percent of searched genomes of the class with a placed call (a hit for the four family-present steps). `(no label)` is hidden and counted in `presence_by_class_metals.notes.tsv`: 177 genomes have no class label, and 42 classes below 25 genomes hold 223 more genomes.

- **`ccs1`** is 97.3% in Sordariomycetes (5,822 of 5,981), 99.0% in Dothideomycetes (2,697 of 2,724), 91.9% in Mucoromycetes (251 of 273) and 94.8% in Saccharomycetes (2,428 of 2,560). It is 0.1% in Agaricomycetes (1 of 1,844) and 0 in Pucciniomycetes (0 of 116), Exobasidiomycetes (0 of 91), Malasseziomycetes (0 of 82), Ustilaginomycetes (0 of 133) and Wallemiomycetes (0 of 51).
- **`pca1_cd_atpase`** is 100% in Orbiliomycetes (67 of 67), 90.6% in Sordariomycetes (5,417 of 5,981), 57.4% in Saccharomycetes (1,469 of 2,560) and 0.8% in Pichiomycetes (24 of 2,929). It is 0 in Schizosaccharomycetes (0 of 67) and Mucoromycetes (0 of 273), 28.3% in Agaricomycetes (521 of 1,844) and 42.0% in Mortierellomycetes (42 of 100).
- **`nrps_fusarinine_type`** is only in Pezizomycotina: Eurotiomycetes 2,493 of 3,201 (77.9%), Sordariomycetes 3,686 of 5,981 (61.6%), Dothideomycetes 1,678 of 2,724 (61.6%), Leotiomycetes 205 of 429 (47.8%), Pezizomycetes 1 of 171, Lecanoromycetes 0 of 478.
- **`nrps_coprinoferrin_type`** is only in Agaricomycetes (674 of 1,844, 36.6%; 122 genera; the 3 largest are Psilocybe 141, Pleurotus 45, Termitomyces 34).
- **`laccase_abr2`** is in Eurotiomycetes 1,116 of 3,201 (34.9%), Sordariomycetes 6, Dothideomycetes 2 and Leotiomycetes 1. **`mco_abr1`** (without the Fet3 dual-hit proteins) is in Eurotiomycetes 1,461 of 3,201 (45.6%), Lecanoromycetes 133 of 478 (27.8%), Dothideomycetes 35, Sordariomycetes 10 and Leotiomycetes 4 (2 more genomes are in hidden groups: Candelariomycetes 1 and Xylobotryomycetes 1). With the dual-hit proteins the counts were 1,636 (51.1%) and 207 (43.3%). **`laccase_diphenol`** is only in Tremellomycetes (215 of 556, 38.7%).
- **Hit only:** `cu_atpase_p1b` is at 89.9% or more in every listed class except Neocallimastigomycetes (0 of 25). `ferric_reductase` is at 86.6% or more in all of them except the same class. `ferroxidase_fet3` ranges from 0 (Wallemiomycetes 0 of 51; Glomeromycetes 0 of 59) to 100%. `nrps_ferrichrome_type` is 0 in Saccharomycetes, Dipodascomycetes, Mucoromycetes and Tremellomycetes, 0.1% in Pichiomycetes, and 97.8 to 98.7% in Dothideomycetes, Eurotiomycetes, Leotiomycetes and Sordariomycetes.

*Percent of genomes is not percent of lineages. Aspergillus, Penicillium and Talaromyces hold 1,105 of the 1,125 `laccase_abr2` genomes, so the Eurotiomycetes percent follows what was sequenced in three genera. Class-level percent says nothing about gain or loss.*

## 5. Gain and loss on the genus tree

### 5.1 Method (same as the carotenoid and melanin runs)

- Tree: the 1,613-tip genus-representative FastTree tree with 30 Microsporidia tips dropped (`results/gainloss/tree.noMicrosporidia.nwk`; identical to the carotenoid and melanin file by `cmp`). Root: the 6 Blastocladiomycota tips. A second root (Chytridiomycota) is in `root_compare.tsv`.
- Genus representative (the rule of the earlier runs, not changed): the file `BFD_dashboard/atlas_data/phylo/genus_representatives.tsv` (1,654 rows, "best genome per genus"; sha256 `b8ea50d3b12b8f2c559007c4373fcb458c77aee8f054a74cbb3d916209a3febe`). The criterion inside the file was not re-derived here (UNVERIFIED beyond those words). 4 representatives have no searched genome (NA). 1,609 tips have data.
- Per tip and step: 1 if the representative has at least one protein with label `assigned` in the step, else 0. `laccase_diphenol` has 1 present representative of 1,650 with data and is not modelled (rule: at least 5 present tips). It is listed in `calls_all_steps.tsv`.
- Mk models ER and ARD (castor), model with the lower AIC, 0.8 rule for a branch, parsimony range of two tie rules.
- Null: tree-aware simulation, N = 2,000 (4 tasks of 500), each step simulated and refitted under its AIC-best model, prevalence-matched (window 10% of the observed present tips), stationary root. After the Fet3 ruling the **full** null was rerun for all six steps, so that the 60 tests stay one q-value family (the null of each step is simulated on its own, but the random draws differ between runs). The as-specified (unmatched) null and Pagel were not run. No BUSCO filter (owner decision of 2026-11-23).
- **Software versions differ from the earlier runs.** This session used castor 1.8.5 and ape 5.8.1; the melanin and mycosporine runs list castor 1.7.10 and ape 5.7.1. Re-running the mycosporine calls here reproduced present tips, ER counts and ARD gains exactly, and moved two ARD cells by 1 to 2 branches (ddgs uncertain 113 against 111; omt losses 153 against 152, uncertain 91 against 93). Counts below can differ from an older environment by that much (`results/gainloss/ros/RUN.md`, reproduction check).

### 5.2 Counts per step (MEASURED, `results/gainloss/metals/summary_steps.tsv`)

| Step | Present / absent tips | Model (lower AIC) and delta AIC (ARD - ER) | Gains (tip / internal) | Losses (tip / internal) | Uncertain branches | Parsimony gains | Gains under ER |
|---|---:|---|---:|---:|---:|---:|---:|
| `ccs1` | 1,086 / 523 | ARD, -17.5 | 1 (1 / 0) | 96 (76 / 20) | 26 | 13 to 23 | 14 |
| `pca1_cd_atpase` | 845 / 764 | ARD, -40.7 | 44 (41 / 3) | 96 (86 / 10) | 197 | 92 to 101 | 60 |
| `nrps_fusarinine_type` | 334 / 1,275 | ARD, -239.7 | 0 | 107 (91 / 16) | 130 | 60 to 92 | 42 |
| `nrps_coprinoferrin_type` | 107 / 1,502 | ARD, -220.2 | 0 | 32 (27 / 5) | 93 | 17 to 18 | 10 |
| `laccase_abr2` | 7 / 1,602 | ER, +2.0 | 4 (2 / 2) | 0 | 0 | 4 | 4 |
| `mco_abr1` (without Fet3 dual-hit proteins) | 66 / 1,543 | ARD, -158.9 | 1 (1 / 0) | 45 (38 / 7) | 106 | 28 to 31 | 27 |

*1,609 tips with data, 0.8 rule, Blastocladiomycota root. **The table shows that the gain count depends on the model: for the two NRPS steps and `mco_abr1` ARD gives 0 to 1 gains and ER gives 10 to 42 (27 for `mco_abr1`), and ARD also leaves 93 to 130 branches uncertain. It does not give one true number of gains.** For `laccase_abr2`, ARD is worse than ER by 2.0 AIC units, so ER is shown.*

- **`ccs1` carries a loss signal mostly on tips.** It is present in 1,086 of 1,609 tips (67.5%). 76 of 96 losses are tip edges. 20 are internal edges.
- **`pca1_cd_atpase` is the only step with many gains.** 44 gains under ARD (41 on tip edges) and 60 under ER. 197 branches are uncertain (ARD loss rate 1.10 and gain rate 0.42). By class, tip gains: Agaricomycetes 15, Tremellomycetes 6, Saccharomycetes 4, Chytridiomycetes 3, Sordariomycetes 3 (`events_by_clade.tsv`).
- **The NRPS steps have 0 gains under ARD with high loss rates (2.66 and 2.77).** `nrps_fusarinine_type` losses: Sordariomycetes 32, Dothideomycetes 26, Eurotiomycetes 16, Leotiomycetes 13 on tip edges. `nrps_coprinoferrin_type` losses: 27 Agaricomycetes tip edges and 5 Agaricomycetes internal edges (50 tips).
- **`laccase_abr2` has 7 present tips** (Emarellia, Neosartorya, Bertia, Tympanopsis, Penicillium, Talaromyces, Scortechinia). 4 gains, 2 of them on internal edges of 2 and 3 tips (Eurotiomycetes and Dothideomycetes). **The Aspergillus representative is absent, although Aspergillus holds 606 of the 1,125 genomes with a call.** The genus tip stands for the genus by the representative rule, so the tip count undercounts the clade. The rates are poorly determined (UNVERIFIED, no confidence interval).
- **`mco_abr1` has 66 present tips and 45 losses** (84 tips and 44 losses before the Fet3 dual-hit proteins were removed). Tip losses: Lecanoromycetes 21, Eurotiomycetes 8, Dothideomycetes 6, Sordariomycetes 1, unlabelled 2. Internal losses: 7 edges (Dothideomycetes 3 edges with 62 tips, Lecanoromycetes 3 with 8 tips, Candelariomycetes 1 with 2 tips). The one gain is a Sordariomycetes tip. 18 tips became absent through the removal, and 1 more loss branch appears. The ARD gain rate is 0.020 and the loss rate 4.87.
- **Root:** the Chytridiomycota root gives the same gains and losses for all six steps. Uncertain branches change for `nrps_fusarinine_type` (130 to 126), `nrps_coprinoferrin_type` (93 to 89) and `mco_abr1` (106 to 118) (`root_compare.tsv`).

### 5.3 Shared events against the tree-aware null

Tests: 15 pairs by 4 event types = 60. BH q is over the 60 tests (the number of tests did not change with the Fet3 ruling, so the BH correction has the same size as before). The null is the prevalence-matched variant (`stationary_match0.1`, N = 2,000; 4 tasks of 500 replicates run locally in the session job, 7,521 to 7,740 s each; `results/gainloss/metals_null/null_summary.tsv`). Each step is simulated under its AIC-best model (ARD for five steps, ER for `laccase_abr2`). No step needed the ER override used for `sod_cuzn` in the ROS set.

**Result: 0 of 60 tests have q below 0.05, and 0 of 60 internal-edge tests do.** Every q is 1.0 after correction (smallest p 0.046). The largest observed co-events (all edges, internal edges in brackets):

| Pair | Event | Observed (internal) | Null mean (95% interval) | p |
|---|---|---:|---|---:|
| `pca1_cd_atpase` x `nrps_fusarinine_type` | co-loss | 14 (1) | 10.95 (4 to 19) | 0.24 |
| `ccs1` x `pca1_cd_atpase` | co-loss | 8 (0) | 7.89 (2 to 15) | 0.52 |
| `nrps_fusarinine_type` x `mco_abr1` | co-loss | 8 (1) | 3.70 (0 to 11) | 0.14 |
| `ccs1` x `nrps_fusarinine_type` | co-loss | 7 (0) | 6.05 (1 to 12) | 0.40 |
| `pca1_cd_atpase` x `mco_abr1` | co-loss | 5 (0) | 2.73 (0 to 8) | 0.21 |
| `ccs1` x `mco_abr1` | co-loss | 2 (0) | 1.36 (0 to 5) | 0.38 |
| `ccs1` x `pca1_cd_atpase` | co-gain | 1 (0) | 0.046 (0 to 1) | 0.046 |
| `laccase_abr2` x `mco_abr1` | gain then loss | 1 (0) | 0.053 (0 to 1) | 0.052 |
| `pca1_cd_atpase` x `mco_abr1` | gain then loss | 1 (0) | 0.36 (0 to 3) | 0.24 |

*Pairs that involve `mco_abr1` are the changed rows (before the ruling: co-loss with `pca1_cd_atpase` 6, with `nrps_fusarinine_type` 6, with `ccs1` 4; p 0.22, 0.43, 0.17). All other pairs have 0 observed co-events or an observed count below the null mean; the two NRPS steps share 0 co-losses against a null mean of 3.96 (their genomes never overlap). `nrps_coprinoferrin_type` x `mco_abr1` has 0 co-losses against 1.29. **The table shows that shared losses are within what independent steps on this tree produce, with every observed count inside the null interval; it does not show independence of the steps, because the null has little power for steps with 0 gains and mostly tip-edge losses.** The `laccase_abr2` x `mco_abr1` p of 0.052 rests on 1 observed branch against a null mean of 0.053; with 60 tests it is not read as a result (q 1.0).*

- **Rerun effect on tests without `mco_abr1`.** The observed counts of all 40 of them are unchanged. Their null p moved in 5 of 40 all-edge tests (largest change 0.009; for example `ccs1` x `pca1_cd_atpase` co-gain 0.040 to 0.046), because the replicate draws are random. Every q stays 1.0. The 2,000 replicates are the only source of this change (UNVERIFIED that it is the only one; the observed side was identical).
- **The tree-blind permutation test disagrees.** It gives q of 0.0016 for `ccs1` x `nrps_fusarinine_type` and for `pca1_cd_atpase` x `nrps_fusarinine_type` (co-loss) and 0.0099 for `nrps_fusarinine_type` x `mco_abr1` (before the ruling 0.037) (`summary_pairs.tsv`, `perm_q`). It ignores tree structure. The tree-aware null is the test used here, and these three pairs have p of 0.40, 0.24 and 0.14 under it.
- **The matched null is a close match for prevalence, not for events.** Null present-tip means are within 3% of the observed counts for all six steps (`ccs1` 1,091 against 1,086; `pca1_cd_atpase` 828 against 845; `nrps_fusarinine_type` 324 against 334; `mco_abr1` 64.9 against 66; `laccase_abr2` 7 against 7). Null losses are above observed for `pca1_cd_atpase` (127.8 against 96), `nrps_fusarinine_type` (113.5 against 107) and `nrps_coprinoferrin_type` (42.1 against 32), which makes a co-loss test with them conservative. **For `mco_abr1` the null losses (31.0, 95% 15 to 49) are below the observed 45**, so a co-loss test with `mco_abr1` is permissive on losses. Null gains are above observed for the two NRPS steps (1.63 and 1.40 against 0) and `mco_abr1` (3.16 against 1), and below observed for `pca1_cd_atpase` (33.6 against 44) (`null_step_diagnostics.tsv`).
- **`laccase_abr2` cannot be tested for co-loss.** It has 0 losses and a null mean of 0 to 0.0005. It has 4 gains; its co-gain tests have 0 observed against null means of 0.005 to 0.121.
- **The earlier one-step sensitivity run** (`results/gainloss/metals_sens_mco_abr1_no_fet3/`, 100 permutations, no null) gave the same `mco_abr1` counts as the main run now does (ARD 1 gain, 45 losses, 106 uncertain). It is superseded.

## 6. Negative results

- `cu_atpase_p1b`, `nrps_ferrichrome_type`, `ferroxidase_fet3` and `ferric_reductase` have no placed call. They are hit only and are not modelled.
- `laccase_diphenol` is not modelled (1 present tip of 1,650 with data). With 1 present tip a rate cannot be estimated (UNVERIFIED, not tried).
- No `nrps_*` step has a gain under ARD. The gain counts under ER (42 and 10) are not supported by the better model.
- `laccase_abr2` gives 4 gains and no loss on 7 tips. No statement about its evolution is supported beyond those 7 tips.
- **Reading trap: `laccase_abr2` has 7 present tips here and 98 in the melanin report.** See the callout at the top. The rebuilt target is 5 leaves of 330 and holds 1,151 of 9,631 rows (12.0%). The older target held more of the hits (REPORTED in `2026-11-27-ros-metal-placement-mco-joint.md`: 3,809 target and 5,822 other side at 0.7 identity on the melanin tree). The two placements define different regions, so the two counts are not comparable. `mco_abr1` had 84 present tips in both reports before the Fet3 ruling; here it now has 66 because the 254 dual-hit proteins are removed. The melanin report was not changed.
- Pagel tests and the unmatched null were not run.

## 7. What was not done, and what would settle it

- **Fet3 dual-hit rule.** The owner ruled that Fet3 hits near ABR1 are not MCO-ABR1 type. I applied it as: a protein is removed if it is assigned in the `mco_abr1` table and has any `ferroxidase_fet3` candidate row of the search (254 proteins). That is my reading of "Fet3 hit" (a candidate row of the Fet3 HMM, with no score threshold beyond the search floor). UNVERIFIED that the owner means the same set. The 141 Fet3-only proteins in the target were never in the call. The `mco_abr1` calls in the melanin report were not changed.
- **Placement quality.** `nrps_coprinoferrin_type` has a median Jaccard of 0.67 and 10 of 100 NNI trees with the same leaf set. `laccase_abr2` has a median Jaccard of 0.71. A tree with more leaves for these steps, or a higher bootstrap count, would show whether the targets hold.
- **A-domain identity.** UNVERIFIED that the A domain cut from a candidate is the same module as the first A domain used for the 14 NRPS references (`2026-11-27-ros-metal-placement-nrps-adomain.md`).
- **`pca1_cd_atpase` target.** It holds 106 of 305 leaves and one reference (P38360). A call means "on the Pca1 side of the tree". It is not a Cd-ATPase call (`2026-11-27-ros-metal-placement-p1b-atpase.md`).
- **Completeness of genomes at tip losses.** A comparison of BUSCO completeness at tip-loss edges against tips that keep the step would show a data effect. Not done.
- **N = 2,000 limits p**, but no test here is near the floor (smallest p 0.046). A larger N would not change the result.
- **No second tree** (no ASTRAL comparison) and no BUSCO-filtered run for these steps.
- **Aliased genomes.** 6 genomes have protein ids with a prefix that differs from the genome table (`prefix_aliases.ros_metal.tsv`). The calls map them by that file. I did not check whether the placements for these 6 used the new or the old protein files (UNVERIFIED).

## 8. Methods and files

Paths are relative to `analysis/pathway_census/`.

| What | Where |
|---|---|
| Per-step source table, uses | `results/calls_ros_metal/step_use.tsv` |
| Per-genome calls (24,363 rows) | `results/calls_ros_metal/genome_calls.tsv.zst` |
| Presence by class | `results/calls_ros_metal/presence_by_class_metals.tsv`, `.notes.tsv` |
| Gain and loss calls, counts, events | `results/gainloss/metals/` (`calls.tsv`, `calls_all_steps.tsv`, `gainloss_counts.tsv`, `summary_steps.tsv`, `summary_pairs.tsv`, `edge_events_primary.tsv`, `events_by_clade.tsv`, `root_compare.tsv`, `RUN.md`) |
| Simulation null | `results/gainloss/metals_null/` |
| Fet3 dual-hit removal (record of the 254 proteins; filtered `mco_abr1` table) | `results/calls_ros_metal/mco_abr1_fet3_dual_removed.tsv`, `results/calls_ros_metal/mco_abr1_no_fet3dual.assigned.tsv.zst` (made by `bin/ros_metal_calls.py`; option `--keep-fet3-dual` restores the old rule) |
| Earlier one-step sensitivity (superseded by the main run) | `results/gainloss/metals_sens_mco_abr1_no_fet3/`, script `bin/sens_mco_abr1_no_fet3.py` |
| Step labels | `results/step5/ros_metal/step_labels.tsv` |
| Scripts | `bin/ros_metal_calls.py`, `bin/make_calls_table.py`, `bin/drop_phylum_calls.py`, `bin/prune_tree_tips.R`, `bin/run_gainloss_roots.R`, `bin/run_null_sim_models.R`, `bin/summarise_null_models.R`, `bin/summarise_gainloss_set.py`, `bin/gainloss_events_by_clade.py`, `bin/gainloss_root_compare.py`, `slurm/gainloss_null_local.sh` |
| Notes this report builds on | `docs/superpowers/notes/2026-11-27-ros-metal-placement-p1b-atpase.md`, `2026-11-27-ros-metal-placement-nrps-adomain.md`, `2026-11-27-ros-metal-placement-mco-joint.md`, `2026-11-27-ros-metal-placement-mco-joint-id07.md`, `2026-11-28-ros-metal-rebuilt-trees-and-sod-floor-140.md` |
