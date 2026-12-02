---
title: "NOX, P1B, NRPS and MCO trees rebuilt from the fixed extraction; sod_cuzn floor 140 table"
subtitle: "Owner decisions of 2026-11-27 and 2026-11-28. PROVISIONAL."
date: 2026-11-28
---

::: {.callout-important}
## Status and limits

- Labels: MEASURED = from a file or log named here; PROPOSED = a choice; UNVERIFIED = not checked. All PROVISIONAL.
- The four trees were rebuilt with representatives read from the files the search used (fixed extraction; `2026-11-27-ros-metal-extraction-fix-and-sod-extra-tree.md`). The old trees and folders are kept as records (`nox_joint`, `p1b_joint`, `nrps_joint`, `mco07_joint`, and their `*_fix` re-placements).
- Method as before: mmseqs2 at 0.5 identity (0.7 for MCO), cap 300 by step-stratified draw (NOX and MCO; P1B default phylum draw; NRPS no draw), `clipkit gappy -g 0.9` for NOX, P1B and MCO and smart-gap for NRPS, no outgroup, raxml-ng LG+G4 with 2 starts, epa-ng with all placements, **NNI bootstrap with 100 replicates for every tree** (`--opt-topology nni`; 25 array tasks of 4, 1 CPU each). The standard 20-replicate runs of the old trees are kept as records.
- Gappy trimming and the step-stratified draw are deviations from the melanin method, kept by owner decision.
- The sod_cuzn rule floor 242.7 is unchanged in `rule_min_score`; the working `min_score` is 140 (owner override, PROVISIONAL; section 4).
:::

## 1. Rebuilt trees (MEASURED)

| Tree | Clusters (old) | Leaves | Alignment, trim | Gaps (smart-gap, not used for gappy trees) | raxml-ng | Prepare job | Placement | NNI task time |
|---|---|---|---|---|---|---|---|---|
| NOX `nox2_joint` | 5,146 (5,563) | 326 = 14 refs + 2 decoys + 10 named + 300 reps | mafft 2,705; gappy 956 columns | 53.3% (2,174 columns, 77.8%) | 1,512 s, logL -283,929.0 | 26 min 4 s, 8 CPUs | 67 min, 4 CPUs in session (SLURM jobs stayed pending on the CPU and memory limits); 248,282 domains | 277 to 387 s |
| P1B `p1b2_joint` | 727 (727) | 305 = 5 refs + 300 reps | mafft 4,008; gappy 1,384 columns | 45.9% (2,788 columns, 71.5%) | 1,935 s, logL -346,006.9 | 34 min 19 s, 8 CPUs | about 46 min, 4 CPUs in session; 66,944 domains | 245 to 384 s |
| NRPS `nrps2_joint` | 130 (182) | 160 = 14 refs + 6 decoys + 10 named + 130 reps | mafft 851; smart-gap 654 columns | 37.7% | 308.5 s, logL -112,139.0 | 5 min 49 s, 8 CPUs | 3 min 0 s, 8 CPUs; 34,177 domains | 63 to 94 s |
| MCO `mco2_joint` (0.7) | 1,231 (1,308) | 330 = 13 refs + 7 decoys + 10 named + 300 reps | mafft 1,903; gappy 822 columns | 31.1% (1,534 columns, 62.1%) | 1,121 s, logL -252,735.1 | 19 min 8 s, 8 CPUs | 5 min 28 s, 8 CPUs; 47,217 domains | 151 to 201 s |

(SOD `sod2_joint` was rebuilt earlier with the fixed extraction: 315 leaves, 497 s, NNI 104 to 147 s per task.)

**Sampling.**
- NOX: with correct sequences all 21,206 NOX-best domains fall in 4 clusters at 0.5 identity (nox_a 2: 12,673 domains; nox_b 2: 12,136 domains; two clusters hold members of both steps), against 49 clusters with the old extraction. The cluster group was set by the plurality of its NOX-best members (the representative of 4 clusters is not always a NOX-best protein). Draw: nox_a 2 of 2, nox_b 2 of 2, ferric_reductase 296 of 5,142. Domains in a cluster with a leaf: 41,645 of 248,282 (16.8%); ferric_reductase 16,836 of 223,473 (7.5%).
- P1B: 300 drawn of 727; 36,427 of 66,944 domains (54.4%) in a cluster with a leaf (cu_atpase_p1b 197 of 358 clusters; pca1_cd_atpase 103 of 207).
- NRPS: all 130 clusters are leaves (100% of the 34,177 domains). With correct sequences the 130 clusters are: ferrichrome 125, fusarinine 3, coprinoferrin 2 (old: 157, 17, 8).
- MCO 0.7: 1,231 clusters; draw ferroxidase_fet3 132 of 932, laccase_abr2 132 of 263, mco_abr1 35 of 35, laccase_diphenol 1 of 1. 15,532 of 47,232 domains (32.9%) are in a cluster with a leaf (mco_abr1 and laccase_diphenol 100%).

## 2. Before and after (MEASURED; `results/step5/ros_metal/rebuild_before_after.tsv`)

Before = the old tree with the fixed extraction and no-outgroup clades (old bootstrap: standard 20 for NOX, P1B, NRPS; NNI 100 for MCO 0.7). After = the rebuilt tree (NNI 100). Rows in target use all rows of the step as denominator; genomes of 23,376.

| Step | Rows | Target leaves before / after | Rows in target before / after | Genomes with a protein in target before / after | Bootstrap trees with a target before / after | Label before / after |
|---|---|---|---|---|---|---|
| nox_a | 12,302 | 7 / 10 | 12,302 / 12,302 | 11,919 / 11,919 | 20/20 / 100/100 | target / target |
| nox_b | 8,904 | 6 / 9 | 8,904 / 8,904 | 8,848 / 8,848 | 20/20 / 100/100 | target / target |
| ferric_reductase | 229,497 | 290 / none | 208,881 / no clade | 22,719 / | 4/20 / 14/100 | family present / family present |
| cu_atpase_p1b | 46,534 | 310 / 304 | 46,534 / 46,534 | 22,875 / 22,875 | 20/20 / 100/100 | family present / family present |
| pca1_cd_atpase | 21,516 | 153 / 106 | 20,458 / 20,458 | 13,234 / 13,234 | 20/20 / 100/100 | target / target |
| nrps_ferrichrome_type | 24,645 | none / none | no clade | | 6/20 / 15/100 | family present / family present |
| nrps_fusarinine_type | 8,845 | 7 / 7 | 8,838 / 8,845 | 8,062 / 8,068 | 20/20 / 100/100 | target / target |
| nrps_coprinoferrin_type | 687 | 18 / 15 | 687 / 687 | 674 / 674 | 20/20 / 100/100 | target / target |
| ferroxidase_fet3 (MCO 0.7) | 35,539 | none / none | no clade | | 27/100 / 14/100 | family present / family present |
| laccase_abr2 | 9,631 | 9 / 5 | 1,151 / 1,151 (1,154 / 1,154 before the 15 not-placed rows) | 1,128 / 1,125 | 100/100 / 100/100 | target / target |
| mco_abr1 | 1,918 | 37 / 41 | 1,915 / 1,915 | 1,895 / 1,895 | 100/100 / 100/100 | target / target |
| laccase_diphenol | 402 | 4 / 4 | 402 / 402 | 215 / 215 | 100/100 / 100/100 | target / target |

(Rows in target for `laccase_abr2` before = 1,154 of 9,616 placed rows in the re-placement `mco07_fix`, after = 1,151 of 9,616.)

**Label changes: none.** Under the stability rule all labels are the same as before the rebuild. Stability after the rebuild (NNI, trees with a target; median Jaccard with the best target):
- NOX: nox_a 100% (Jaccard 1.00); nox_b 100% (0.90); ferric_reductase 14% (no target in the best tree).
- P1B: cu_atpase_p1b 100% (target is 304 of 305 leaves, 99.7%); pca1_cd_atpase 100% (0.99; 38 of 100 trees give the same leaf set).
- NRPS: ferrichrome 15%; fusarinine 100% (93 of 100 same leaf set); coprinoferrin 100% (0.67; 10 of 100 same leaf set).
- MCO 0.7: ferroxidase_fet3 14%; laccase_abr2 100% (0.71); mco_abr1 100% (0.98); laccase_diphenol 100% (1.00).
- No step carries the Jaccard flag. nox_a, nox_b and pca1_cd_atpase pass the rule on their own. `cu_atpase_p1b` fails the 90% leaf rule, `ferric_reductase`, `nrps_ferrichrome_type` and `ferroxidase_fet3` have no stable target. The full table is `results/step5/ros_metal/step_labels.tsv` (rebuilt trees "carried forward"; old trees "RECORD ONLY"; the table before this change is `step_labels_before_rebuild.tsv`).

**Ferric reductase without NOX-type placements (rebuilt tree).** 229,497 rows; 6,354 are NOX-type (placed in a nox_a or nox_b target); 223,143 remain. Genomes: 23,034 with a row, 22,972 after the exclusion (98.3% of 23,376). On the old tree: 6,460 and 223,037; genomes 22,960.

## 3. The 15 `laccase_abr2` rows (owner decision 2)

These rows are **not placed** (`mco2_joint/laccase_abr2_not_placed.tsv`; 12 `hit_end_exceeds_protein_length`, 3 `id_not_in_protein_file`). Cause: their genome protein files were rewritten on 2026-11-26 (02:21 to 02:45), after the melanin search (2026-11-24 15:25) that produced the rows. No further action.

## 4. sod_cuzn: floor 242.7 against 140 (140 = working value, owner override, PROVISIONAL)

Both columns come from the floor-100 search of the unchanged HMM (all 23,376 genomes); placement on `sod2_joint` (the 2,867 Basidiomycota, Mucoromycota and Chytridiomycota extras were in the tree; the other 1,070 rows scoring 140 to 242.7 were placed on it afterwards in `sod2_floor_rest/`). `results/step5/ros_metal/sod_floor_check/sod_cuzn_242_vs_140.tsv`.

| Phylum (genomes) | Rows at 242.7 | In target | Genomes with a row / in target | Rows at 140 | In target | Not placed | Genomes with a row / in target |
|---|---|---|---|---|---|---|---|
| Ascomycota (19,203) | 19,367 | 19,367 | 18,464 / 18,464 | 19,933 | 19,906 | 0 | 18,693 / 18,693 |
| Basidiomycota (3,242) | 477 | 477 | 464 / 464 | 2,436 | 2,152 | 0 | 1,818 / 1,802 |
| Mucoromycota (292) | 0 | 0 | 0 / 0 | 772 | 406 | 0 | 288 / 282 |
| Chytridiomycota (83) | 0 | 0 | 0 / 0 | 136 | 120 | 0 | 54 / 54 |
| Other phyla (556) | 2 | 2 | 2 / 2 | 506 | 455 | 0 | 345 / 341 |
| All (23,376) | 19,846 | 19,846 | 18,930 / 18,930 | 23,783 | 23,039 | 0 | 21,198 / 21,172 |

At 140 the candidate set has 23,783 rows, not the 22,713 expected from 19,846 + 2,867: 1,070 more rows score 140 to 242.7 in Ascomycota (566) and in other early-diverging phyla (504; Kickxellomycota 219, Mortierellomycota 109, Glomeromycota 75, Basidiobolomycota 72, Zoopagomycota 11, Blastocladiomycota 10, Monoblepharomycota 7, Aphelidiomycota 1). The 19,846 old rows are a subset with identical scores. The min_scores tables are described in `results/search/ros_metal_full/RUN.md` (new tables with sha256 next to the old ones).

## 5. Open owner decisions

1. Whether the NOX tree should carry more NOX leaves: all NOX proteins fall in 4 clusters at 0.5 identity, so the NOX regions have 2 representatives each (nox_a target 10 leaves, nox_b 9). A higher identity (0.7) would give more leaves.
2. SLURM: jobs of 4 to 8 CPUs stayed pending for hours on the account CPU and memory limits; two placements ran inside the session job.
