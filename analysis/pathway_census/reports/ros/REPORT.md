---
title: "Antioxidant (ROS) steps across 23,376 fungal genomes"
subtitle: "Placed calls for four steps, presence by class, and gain and loss on the genus tree. PROVISIONAL."
date: 2026-11-29
date-modified: today
author: "Stajich Lab"
toc-depth: 3
---

<!-- DRAFT for the main session to install as analysis/pathway_census/reports/ros/REPORT.md. Paths are relative to analysis/pathway_census/. -->

::: {.callout-important}
## What this is, and where it stops being reliable

- This is a working analysis. Nothing here was tested at the bench. The pathway file has `verified: false`. All calls are PROVISIONAL.
- **A "placed call" means: at least one protein of the genome sits in a tree region ("target") that is bounded by labelled reference leaves. It is not an ortholog call and not a function call.** The region is a property of one sampled tree (315 or 326 leaves), not a biological estimate.
- A step counts as placed only when its label is `target` under the owner's stability rule (2026-11-29). A step has a target if and only if (a) the target holds 90% or less of the leaves of the tree, (b) the best-tree target exists in 80% or more of the 100 NNI bootstrap trees, and (c) 50% or more of the step's proteins in the target are not in the target of another step. `nox_a` and `nox_b` keep `target` by owner ruling. Steps labelled `family present` or `RECORD ONLY` are not used in gain and loss.
- The bootstrap is NNI only (100 replicates). The trees have no outgroup. Alignments are gap-trimmed with `clipkit gappy -g 0.9`. These are owner-accepted deviations from the melanin method.
- The denominator is 23,376 searched genomes. 987 genomes of the genome table (24,363) have no protein file. They are never counted as absent. They are listed per class in `results/calls_ros_metal/presence_by_class_ros.tsv` (column `n_no_protein_file`).
- An absent call is not a loss. A missing hit can be a real loss, a cutoff effect, a divergent protein or an incomplete assembly. Most gain and loss events below are on tip edges, where one genome stands for a genus.
- **`sod_cuzn` depends on `ccs1`, which is reported in the metals report only.** Both steps are placed on the same tree (`sod2_joint`, 315 leaves): the `sod_cuzn` target has 23 leaves and the `ccs1` target 143. The `ccs1` placed calls, gain and loss and co-event tests are in the metals report (owner decision 2026-11-29: `ccs1` stays there). No `ccs1` number is repeated here. The exact form of the dependency is my reading of the owner's instruction (shared tree, and the `ccs1` target is one of the other-step targets in rule (c)); it is UNVERIFIED that the owner meant more.
- Gain and loss use one genome per genus (1,609 tips with data). They are descriptive. The tree-aware null has a p floor of 0.0005 (N = 2,000).
:::

::: {.callout-note}
## Update 2026-12-05: BUSCO sensitivity

- BUSCO ≥90 (1,282 tips): 0 of 24 co-event tests have q below 0.05 (minimum p 0.004). Run `results/gainloss/ros_busco90`, null `ros_busco90_null`.
- `sod_cuzn` has an ARD gain rate of 0. Its null needs `--force_er sod_cuzn`, as in the unfiltered run. The first filtered array (job 32748317) failed with "no simulated vector within the prevalence window". The rerun is job 32748787, and it completed.
- Synthesis section 3.8 compares this with the melanin and metals sets.
:::

## 1. Findings

- **Four ROS steps have a stable target on their trees: `sod_cuzn`, `sod_cu_only`, `nox_a` and `nox_b`.** A placed call is present in 21,172 (90.6%), 16,479 (70.5%), 11,919 (51.0%) and 8,848 (37.9%) of 23,376 genomes. At least one of the four is present in 21,756 genomes (93.1%). None of the four is present in 1,620 genomes (6.9%).
- **The NOX steps are almost only in Pezizomycotina.** `nox_a` is called in 11,917 Ascomycota genomes and 2 outside Ascomycota (1 Basidiomycota, 1 without phylum label) (MEASURED, `genome_calls.tsv.zst`). `nox_b` is the same (8,846 and 2). In Saccharomycetes both are 0 of 2,560. In Pichiomycetes `nox_a` is 2 of 2,929 and `nox_b` is 1.
- **`sod_cuzn` depends on the score floor.** At the working floor of 140 it has 21,172 genomes with a placed call. At the rule floor of 242.7 it had 18,930 (81.0% of 23,376). The difference is mostly Basidiomycota (464 to 1,802 genomes of 3,242) and early-diverging lineages (Mucoromycota 0 to 282 of 292) (section 3).
- **Gain and loss: every ROS step is mostly losses on this tree.** Under the model with the lower AIC (ARD for all four), the branch counts are 0 gains and 110 losses (`sod_cuzn`), 8 and 52 (`sod_cu_only`), 1 and 69 (`nox_a`), 3 and 58 (`nox_b`). 90% or more of events sit on tip edges (section 5). `sod_cuzn` is present in 1,381 of 1,609 tips (85.8%) and carries little information on gains.
- **Two co-loss pairs exceed the tree-aware null: `nox_a` with `nox_b` (16 branches observed, null mean 5.07, p 0.0040, q 0.048) and `sod_cuzn` with `sod_cu_only` (13 against 4.25, p 0.0015, q 0.036).** Both are almost entirely tip edges (internal edges: 0 and 1). The other four co-loss pairs and every co-gain test are within chance after correction (section 5.3). The null does not model missing data or a shared technical cause.

## 2. Step labels and the reasons

Rows of `results/step5/ros_metal/step_labels.tsv` with status "carried forward". Trees: `sod2_joint` (315 leaves), `nox07_joint` (326 leaves, identity 0.7). Bootstrap: NNI, 100 replicates. "Exclusive" is the share of the step's proteins with no hit of another step on the same tree.

| Step | Label | Target leaves of tree leaves (fraction) | Bootstrap trees with a target | Exclusive share | Median Jaccard | Reason |
|---|---|---|---|---|---|---|
| `sod_cuzn` | target | 23 of 315 (0.073) | 92 of 100 | 1.000 | 0.74 | passes the rule |
| `sod_cu_only` | target | 140 of 315 (0.444) | 84 of 100 | 1.000 | 0.99 | passes the rule |
| `nox_a` | target | 14 of 326 (0.043) | 100 of 100 | 1.000 | 0.93 | passes the rule; owner ruling also keeps it |
| `nox_b` | target | 12 of 326 (0.037) | 100 of 100 | 0.728 | 1.00 | passes the rule; owner ruling also keeps it |
| `ferric_reductase` | family present | none in the best tree | 16 of 100 (below 80%) | 0.989 | n/a | no stable target; hit only, not used in gain and loss |

*`sod_cuzn` is the weakest placed step: its target has 23 leaves and its median Jaccard is 0.74. The `ferric_reductase` row is listed because it shares the NOX tree. It is a metal-pathway step (siderophore iron) and is also in the metals draft.*

Rows with status RECORD ONLY (the 0.5-identity NOX tree `nox2_joint`, the old-extraction trees and the 0.5-identity SOD tree) are not used. The label of every step is the same on the old and the rebuilt trees.

**Reading trap: three counts for `sod_cuzn` are all correct.** 23,783 rows are candidates at floor 140. 23,039 of them (96.9%) are in the target. 21,172 genomes carry at least one of the 23,039. The step has no protein that failed placement (not placed: 0).

## 3. Per-genome calls by step

Source: `results/calls_ros_metal/step_use.tsv`, `genome_calls.tsv.zst` (one row per genome of the 24,363 in the genome table; `searched` = 1 for 23,376). Percent is of 23,376.

| Step | Use | Rows | Rows in target | Genomes with a placed call (percent of 23,376) |
|---|---|---:|---:|---:|
| `sod_cuzn` (floor 140) | placed | 23,783 | 23,039 | 21,172 (90.6%) |
| `sod_cu_only` | placed | 24,216 | 24,209 | 16,479 (70.5%) |
| `nox_a` (nox07_joint) | placed | 12,302 | 12,302 | 11,919 (51.0%) |
| `nox_b` (nox07_joint) | placed | 8,904 | 8,904 | 8,848 (37.9%) |
| `ferric_reductase` | family present, hit only | 229,497 | not placed | 23,034 (98.5%) with a hit |

*The counts equal the counts in the notes `2026-11-28-ros-metal-rebuilt-trees-and-sod-floor-140.md` and `2026-11-28-ros-metal-nox-joint-id07.md` (checked by the table-building script).*

**`sod_cuzn` at floor 242.7 against floor 140** (`results/step5/ros_metal/sod_floor_check/sod_cuzn_242_vs_140.tsv`, carried from the note of 2026-11-28; the 140 column is the working value by owner override):

| Phylum (genomes) | Genomes in target at 242.7 | Genomes in target at 140 |
|---|---:|---:|
| Ascomycota (19,203) | 18,464 | 18,693 |
| Basidiomycota (3,242) | 464 | 1,802 |
| Mucoromycota (292) | 0 | 282 |
| Chytridiomycota (83) | 0 | 54 |
| Other phyla (556) | 2 | 341 |
| All (23,376) | 18,930 | 21,172 |

*The 140 column holds more genomes because the floor admits lower-scoring hits in Basidiomycota and early-diverging phyla. The table does not show that the added hits are true Cu/Zn SOD. 744 of the 23,783 rows (3.1%) fall outside the target.*

The NOX steps and the ferric reductase step: 8,285 genomes have both `nox_a` and `nox_b` (MEASURED, `genome_calls.tsv.zst`); 12,482 have at least one. The two targets share 0 leaves and 0 proteins (`2026-11-28-ros-metal-nox-joint-id07.md`).

## 4. Presence by class

`results/calls_ros_metal/presence_by_class_ros.tsv` has one row per class with 25 or more searched genomes (27 classes). Order: phylum by number of searched genomes, then subphylum, then class. Columns hold the count and the percent of searched genomes of the class with a placed call (hit only for `ferric_reductase`). `(no label)` is hidden and counted in `presence_by_class_ros.notes.tsv`: 177 searched genomes have no class label, and 42 classes with fewer than 25 genomes hold 223 more genomes.

- **`sod_cuzn`** is at 98 to 99% in the large Pezizomycotina classes: Dothideomycetes 2,692 of 2,724 (98.8%), Eurotiomycetes 3,169 of 3,201 (99.0%), Sordariomycetes 5,877 of 5,981 (98.3%). It is 68.3% in Agaricomycetes (1,259 of 1,844) and 0 in Pucciniomycetes (0 of 116), Exobasidiomycetes (0 of 91), Malasseziomycetes (0 of 82), Ustilaginomycetes (0 of 133), Wallemiomycetes (0 of 51) and Neocallimastigomycetes (0 of 25).
- **`sod_cu_only`** splits Saccharomycotina: Pichiomycetes 2,905 of 2,929 (99.2%), Saccharomycetes 612 of 2,560 (23.9%), Dipodascomycetes 91 of 393 (23.2%). It is 0 in Schizosaccharomycetes (0 of 67) and Mucoromycetes (0 of 273), and 4.8% in Agaricomycetes (89 of 1,844). It is 96.6% in Pucciniomycetes (112 of 116) and 98.0% in Wallemiomycetes (50 of 51).
- **`nox_a`** is 96.3% in Sordariomycetes (5,759 of 5,981), 94.8% in Eurotiomycetes (3,035 of 3,201), 84.9% in Dothideomycetes (2,314 of 2,724) and 0 in Orbiliomycetes (0 of 67). It is 0 in all Saccharomycotina classes except 2 of 2,929 Pichiomycetes.
- **`nox_b`** is 96.0% in Sordariomycetes (5,743 of 5,981), 89.6% in Orbiliomycetes (60 of 67), 71.1% in Dothideomycetes (1,938 of 2,724) and only 12.0% in Eurotiomycetes (383 of 3,201).
- **`ferric_reductase` (hit only)** is at 86.6% or more in every listed class except Neocallimastigomycetes (0 of 25). A hit at this step means "family present". It does not separate classes.

*Percent of genomes is not percent of lineages. Genome counts follow what was sequenced. Eurotiomycetes and Sordariomycetes are large because many strains are sequenced. Class-level percent says nothing about gain or loss, which has no tree here.*

## 5. Gain and loss on the genus tree

### 5.1 Method (same as the carotenoid and melanin runs)

- Tree: the 1,613-tip genus-representative FastTree tree with 30 Microsporidia tips dropped (`results/gainloss/tree.noMicrosporidia.nwk`; `cmp` shows it is identical to the carotenoid and melanin file). Root: the 6 Blastocladiomycota tips. A second root (Chytridiomycota, 36 tips) is in `root_compare.tsv`.
- Genus representative (the rule of the earlier runs, not changed): the file `BFD_dashboard/atlas_data/phylo/genus_representatives.tsv` (1,654 rows, "best genome per genus" in its README of the trehalose analysis; sha256 `b8ea50d3b12b8f2c559007c4373fcb458c77aee8f054a74cbb3d916209a3febe`). The selection criterion inside the file was not re-derived here (UNVERIFIED beyond the words "best genome per genus"). 4 representatives have no searched genome and are NA. 1,609 tips have data.
- Per tip and step: 1 if the representative has at least one protein with label `assigned` in the step, else 0. The sources are the assigned tables of section 3 (sod_cuzn from `results/calls_ros_metal/sod_cuzn_floor140.assigned.tsv.zst`). Aliased protein prefixes use `prefix_aliases.ros_metal.tsv` (6 genomes).
- Mk models ER and ARD (castor). The model with the lower AIC is reported. A branch is a gain or a loss only when both ends have probability 0.8 or more. Parsimony gains are given as a range of two tie rules.
- Null: tree-aware simulation, N = 2,000 (4 tasks of 500), each step simulated and refitted under its AIC-best model, prevalence-matched (window 10% of the observed present tips), stationary root. **`sod_cuzn`: the observed fit is ARD, the null uses ER (the owner accepted this on 2026-11-29).** The observed analysis uses ARD (AIC 848.2; ER 860.5; ARD is better by 12.4). The null simulates and refits `sod_cuzn` under ER (AIC 860.5). Reason: the ARD gain rate is 0 (boundary), the stationary root is then "absent", and no replicate reached the window in 2,000,000 draws (the first null run stopped with the message "no simulated vector within the prevalence window after 2e+06 draws"; I deleted those four logs when I restarted, so only this description remains). The as-specified (unmatched) null and Pagel were not run.
- No BUSCO filter (owner decision of 2026-11-23).
- **Software versions differ from the earlier runs.** This session used castor 1.8.5 and ape 5.8.1; the melanin and mycosporine runs list castor 1.7.10 and ape 5.7.1. Re-running the mycosporine calls here reproduced present tips, ER counts and ARD gains exactly, and moved two ARD cells by 1 to 2 branches (ddgs uncertain 113 against 111; omt losses 153 against 152, uncertain 91 against 93). Counts below can differ from an older environment by that much (`results/gainloss/ros/RUN.md`, reproduction check).

### 5.2 Counts per step (MEASURED, `results/gainloss/ros/summary_steps.tsv`)

| Step | Present / absent tips | Delta AIC (ARD - ER) | Gains (tip / internal) | Losses (tip / internal) | Uncertain branches | Parsimony gains | Gains under ER |
|---|---:|---:|---:|---:|---:|---:|---:|
| `sod_cuzn` | 1,381 / 228 | -12.4 | 0 (0 / 0) | 110 (90 / 20) | 9 | 8 to 17 | 0 |
| `sod_cu_only` | 1,026 / 583 | -12.1 | 8 (8 / 0) | 52 (47 / 5) | 53 | 16 to 25 | 17 |
| `nox_a` | 745 / 864 | -128.2 | 1 (1 / 0) | 69 (62 / 7) | 12 | 5 to 11 | 5 |
| `nox_b` | 619 / 990 | -122.5 | 3 (2 / 1) | 58 (47 / 11) | 21 | 24 to 28 | 6 |

*1,609 tips with data, 0.8 rule, Blastocladiomycota root, ARD has the lower AIC for all four steps. The gain count depends on the model: for `sod_cu_only` ER gives 17 gains against 8 under ARD, for `nox_b` 6 against 3. **The table shows that loss counts are stable between models and gain counts are not; it does not give one true number of gains.***

- **`sod_cuzn` carries little information on gains.** It is present in 1,381 of 1,609 tips (85.8%). Its ARD gain rate is 0 and both models give 0 gains. All 110 losses are branches to absent tips or absent clades. The two ΔAIC values for `sod_cuzn` and `sod_cu_only` (12.4 and 12.1) are small against those of the NOX steps (122 to 128).
- **Root:** the Chytridiomycota root gives the same gains and losses for `sod_cuzn`, `nox_a` and `nox_b`. For `sod_cu_only` it gives 10 gains, 51 losses and 48 uncertain branches (against 8, 52 and 53) (`root_compare.tsv`).
- **Events by clade** (`events_by_clade.tsv`, tip edges of 3 or more events): `sod_cuzn` losses: Agaricomycetes 32, Lecanoromycetes 25, Sordariomycetes 4, Glomeromycetes 3; internal losses: 8 edges in Agaricomycetes (32 tips). `sod_cu_only` losses: Lecanoromycetes 10, Sordariomycetes 7, Leotiomycetes 4, Dothideomycetes 3, Eurotiomycetes 3; gains: Chytridiomycetes 3 tip edges. `nox_a` losses: Lecanoromycetes 21, Dothideomycetes 16, Sordariomycetes 9, Eurotiomycetes 7, Leotiomycetes 4. `nox_b` losses: Eurotiomycetes 13, Lecanoromycetes 11, Sordariomycetes 9, Pezizomycetes 5, Leotiomycetes 3; one internal gain edge of 881 tips (top label Sordariomycetes, purity 0.317), and 4 internal loss edges in Eurotiomycetes (33 tips) and 4 in Lecanoromycetes (93 tips).
- **The single internal `nox_b` gain edge has 881 tips and a purity of 0.317.** It is a large mixed clade, not a class. I did not examine which clades it joins (UNVERIFIED reading).

### 5.3 Shared events against the tree-aware null

Tests: 6 pairs by 4 event types = 24. BH q is over the 24 tests of the set. The null is the prevalence-matched variant (`stationary_match0.1`, N = 2,000, so the smallest p is 0.0005; `results/gainloss/ros_null/null_summary.tsv`, `results/gainloss/ros/summary_pairs.tsv`). `sod_cuzn` is simulated under ER while its observed fit is ARD (AIC 848.2 against 860.5 for ER; section 5.1), so every pair with `sod_cuzn` rests on that choice. The owner accepted it on 2026-11-29.

| Pair | Event | Observed on all edges (internal) | Null mean (95% interval) | p | q |
|---|---|---:|---|---:|---:|
| `nox_a` x `nox_b` | co-loss | 16 (0) | 5.07 (1 to 12) | 0.0040 | 0.048 |
| `sod_cuzn` x `sod_cu_only` | co-loss | 13 (1) | 4.25 (1 to 9) | 0.0015 | 0.036 |
| `sod_cuzn` x `nox_a` | co-loss | 11 (0) | 4.76 (1 to 11) | 0.030 | 0.17 |
| `sod_cuzn` x `nox_b` | co-loss | 7 (0) | 3.95 (0 to 10) | 0.16 | 0.42 |
| `sod_cu_only` x `nox_a` | co-loss | 6 (0) | 4.42 (0 to 11) | 0.30 | 0.72 |
| `sod_cu_only` x `nox_b` | co-loss | 7 (0) | 3.64 (0 to 10) | 0.13 | 0.39 |
| `sod_cu_only` x `nox_a` | co-gain | 1 (0) | 0.036 (0 to 1) | 0.035 | 0.17 |
| `sod_cu_only` x `nox_b` | co-gain | 1 (0) | 0.035 (0 to 1) | 0.035 | 0.17 |
| `nox_a` x `nox_b` | co-gain | 1 (0) | 0.072 (0 to 1) | 0.073 | 0.29 |

*Co-gain and co-loss rows only. The 12 gain-with-loss and loss-with-gain tests have 0 or 1 observed branches and q of 0.37 to 1.0 (the `nox_a` x `nox_b` loss-then-gain test has 1 observed against 0.11, p 0.11). Co-gains with `sod_cuzn` cannot be tested (0 gains). **The table shows that two co-loss pairs are above a tree-aware null at q below 0.05, with all but one of the 29 branches on tip edges; it does not show a functional link, because a missed hit in one genome counts as a loss in both steps if the cause is shared (for example a small or incomplete assembly) and the null does not model missing data.***

- **Internal-edge co-events:** 0 observed in 23 of 24 tests and 1 (`sod_cuzn` x `sod_cu_only` co-loss, null mean 0.51, p 0.41). Internal-edge events cannot come from a single incomplete assembly, and there are none to report.
- **The matched null is not a close match for `sod_cuzn`.** Observed 1,381 present tips, null mean 1,335 (95% 1,249 to 1,436). Observed 0 gains and 110 losses, null mean 9.6 gains and 85.5 losses (`null_step_diagnostics.tsv`). With more losses and gains in the null than observed gains, a co-loss test with `sod_cuzn` is conservative on gains and permissive on losses (null 85.5 against 110 observed). For the other three steps the null present-tip means (1,029, 739, 622) are within 1% of observed (1,026, 745, 619).
- **`nox_a` and `nox_b` share no leaf and no protein in their targets.** Both are near 0 in Saccharomycotina and Agaricomycetes (section 4). I did not test whether the 16 shared loss branches are one pattern across Pezizomycotina or independent tip events (the events by clade are in `events_by_clade.tsv`; all 16 shared branches are tip edges; internal-edge co-losses: 0).
- **The permutation test (tree-blind, 10,000 permutations) gives q of 0.0004 to 0.0018 for all 6 co-loss pairs and q of 0.0033 to 0.026 for 3 co-gain pairs** (`summary_pairs.tsv`, `perm_q`). The tree-aware null is the test used here. The tree-blind test is too permissive for clustered traits.

## 6. Negative results

- `ferric_reductase` has no stable target on the NOX tree (target in 16 of 100 NNI trees). It is shown as hit only and is not modelled.
- `sod_cuzn` has no gain under either model. The step cannot be used to place gains on this tree.
- No co-gain is observed for any ROS pair except 1 branch in each of `sod_cu_only` with `nox_a`, `sod_cu_only` with `nox_b` and `nox_a` with `nox_b`. These branches are 1 each, from steps with 1 to 8 gains (`summary_pairs.tsv`).
- The first null run failed for `sod_cuzn` as specified (section 5.1). It was fixed by simulating that step under ER. The fix changes the null of every pair with `sod_cuzn`.
- Pagel tests and the unmatched null were not run, so no statement on them is made.

## 7. What was not done, and what would settle it

- **Placement quality.** The NOX tree has 14 `nox_a` and 12 `nox_b` target leaves in 326 leaves, drawn from 4 and 5 clusters at 0.7 identity. All NOX-best proteins (12,198 `nox_a`, 7,344 `nox_b` in the 0.7 clusters) fall in clusters that have a leaf (`2026-11-28-ros-metal-nox-joint-id07.md`). A tree with more NOX leaves would test how much the target depends on sampling.
- **`sod_cuzn` target of 23 leaves and a Jaccard of 0.74.** A tree with more `sod_cuzn` leaves, or a higher bootstrap count, would show whether the 92% target frequency holds.
- **Basidiomycota SOD calls at floor 140.** 2,436 rows in Basidiomycota score 140 or more and 2,152 are in the target. No reference check of these rows was done (UNVERIFIED that they are Cu/Zn SOD).
- **Completeness of the genomes at the tip losses.** A comparison of BUSCO completeness at tip-loss edges against tips that keep the step would show a data effect. Not done.
- **N = 2,000 limits p.** A larger N (for example 20,000) would resolve tests at the floor. Not done.
- **No second tree.** No ASTRAL comparison and no BUSCO-filtered run were made for these steps.
- **Aliased genomes.** 6 genomes have protein ids with a prefix that differs from the genome table (`prefix_aliases.ros_metal.tsv`). The calls map them by that file. I did not check whether the placements for these 6 used the new or the old protein files (UNVERIFIED).

## 8. Methods and files

Paths are relative to `analysis/pathway_census/`.

| What | Where |
|---|---|
| Per-step source table, uses | `results/calls_ros_metal/step_use.tsv` |
| Per-genome calls (24,363 rows) | `results/calls_ros_metal/genome_calls.tsv.zst` |
| Merged `sod_cuzn` floor 140 table | `results/calls_ros_metal/sod_cuzn_floor140.assigned.tsv.zst` |
| Presence by class | `results/calls_ros_metal/presence_by_class_ros.tsv`, `.notes.tsv` |
| Gain and loss calls, counts, events | `results/gainloss/ros/` (`calls.tsv`, `gainloss_counts.tsv`, `summary_steps.tsv`, `summary_pairs.tsv`, `edge_events_primary.tsv`, `events_by_clade.tsv`, `root_compare.tsv`, `RUN.md`) |
| Simulation null | `results/gainloss/ros_null/` |
| Step labels | `results/step5/ros_metal/step_labels.tsv` |
| Scripts | `bin/ros_metal_calls.py`, `bin/make_calls_table.py`, `bin/drop_phylum_calls.py`, `bin/prune_tree_tips.R`, `bin/run_gainloss_roots.R`, `bin/run_null_sim_models.R` (option `--force_er`), `bin/summarise_null_models.R`, `bin/summarise_gainloss_set.py`, `bin/gainloss_events_by_clade.py`, `bin/gainloss_root_compare.py`, `slurm/gainloss_null_local.sh` |
| Tests | `tests/test_ros_metal_calls.py`, `tests/test_make_calls_table.py`, `tests/test_summarise_gainloss_set.py`, `tests/test_gainloss_events_by_clade.py` |
| Notes this report builds on | `docs/superpowers/notes/2026-11-27-ros-metal-placement-sod-fold.md`, `2026-11-27-ros-metal-placement-nox-fre.md`, `2026-11-28-ros-metal-rebuilt-trees-and-sod-floor-140.md`, `2026-11-28-ros-metal-nox-joint-id07.md` |
