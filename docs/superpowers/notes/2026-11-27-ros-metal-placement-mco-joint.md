---
title: "Census step 5, joint tree 5 (built): multicopper oxidase, melanin laccase and MCO steps with ferroxidase_fet3"
subtitle: "New candidate union, new tree, no outgroups, NNI bootstrap. PROVISIONAL."
date: 2026-11-27
---

::: {.callout-important}
## Status and limits

- All results are PROVISIONAL (`verified: false`). Labels: MEASURED = from a file or log named here; PROPOSED = a choice; UNVERIFIED = not checked.
- The melanin branch was not modified. Its candidate tables (`melanin_myco_full`, read from the worktree `DeltaGain_Fungi_wt_step5b`) and its three step HMMs were copied. Floors are the melanin and ROS/metal step values (MEASURED copies in `results/step3/mco_min_scores.tsv`).
- **`ferroxidase_fet3` has no target.** Its 7 references do not form a region free of other labelled leaves: the smallest side that holds them has 60 leaves and also holds the two `mco_abr1` references (ABR1 Q4WZB4, A2R3T0), the decoy G2WRK6 (LAC1 of V. dahliae) and the named leaf W3X7K0 (PfmaD). Label: "family present". NNI bootstrap: a target exists in 2 of 100 trees.
- **`laccase_abr2` holds 2,023 of 9,631 hits in its target (21.0%).** 7,563 are on the other side. This agrees with the melanin run (REPORTED: 3,809 target, 5,822 decoy side at 0.7 identity).
- Cluster identity 0.5 gives 167 clusters. `mco_abr1` has 3 clusters and `laccase_diphenol` 1. The sampling is coarse for these steps. The melanin runs used 0.8 and 0.95.
- Deviations from the melanin method (owner decisions): `clipkit gappy -g 0.9`; NNI bootstrap; no outgroup. The step-stratified draw was set but not needed (167 clusters under the cap of 300, all kept).
- Target = tree region, not an ortholog set.
:::

Record: `analysis/pathway_census/results/step5/ros_metal/mco_joint/`, inputs `inputs_mco/`. The earlier note `2026-11-27-ros-metal-placement-mco-fet3.md` (Fet3 hits on the old melanin tree) is kept as a record.

## 1. Steps and candidate set (MEASURED)

| Step | Pathway | HMM length | min_score | Rows |
|---|---|---|---|---|
| ferroxidase_fet3 | siderophore_iron | 611 | 601.3 | 35,539 |
| laccase_abr2 | melanin_dhn | 587 | 464.3 | 9,631 |
| mco_abr1 | melanin_dhn | 686 | 638.2 | 1,918 |
| laccase_diphenol | melanin_ldopa | 624 | 1,127.7 | 402 |

- No other multicopper oxidase step exists in the ROS/metal pathway files (checked in `pathways/*.yaml`; `ferroxidase_fet3` is the only one; L-ascorbate oxidase and bilirubin oxidase are decoys).
- The melanin search and the ROS/metal search used different chunk files, so the rows were merged into one chunk (`results/search/mco_all_in/`). Union: 47,232 proteins; 46,974 hit one step, 258 hit two (254 `ferroxidase_fet3` with `mco_abr1`, 4 `laccase_abr2` with `mco_abr1`). The melanin search ran on the same 23,376 genomes (REPORTED); 6 genomes had changed protein files between the searches (REPORTED, not corrected).
- Domains: 47,219 of 47,232 cut (13 failures). The extraction also dropped 11,947 duplicate rows. These came from leftover chunk files of a first, failed union run; they were removed before the placement, and the duplicates did not change the domain set (47,219 unique proteins).

## 2. Leaves (MEASURED)

- References (13): ferroxidase_fet3 P38993, P43561, Q09920, P78591, E9R598, Q4PIF8, I1RMG9; laccase_abr2 E9RBR0 (Abr2); mco_abr1 Q4WZB4 (Abr1), A2R3T0; laccase_diphenol J9VQZ4, J9VY90, Q55P57.
- Decoys (7 of 9 pass the screen): P06811 (LAC1 N. crassa), G2WRK6 (LAC1 V. dahliae), P37064 (L-ascorbate oxidase), P17489, Q70KY3, Q0CCX6, P0DYC3. Q12737 (bilirubin oxidase) and Q8LPL3 fail the screen.
- Named leaves (10): reviewed fungal Pfam PF00394 members below all floors: W3X7K0, Q12541, Q12719, Q02081, Q99056, O59896, Q02497, D0VWU3, S8FGV1, Q01679 (white-rot and other laccases; UniProt text in `inputs_mco/leaves/provenance.tsv`).
- Outgroups: none (owner decision). The 6 candidate outgroups (cucumber and cabbage ascorbate oxidase, rice LAC14, Pleurotus POX1, Cryphonectria LAC-1, yeast GMC1) are kept in `inputs_mco/outgroups_not_used.faa`.

## 3. Clustering, tree and sampling

| Item | Value (MEASURED) |
|---|---|
| mmseqs2 | `--min-seq-id 0.5 -c 0.8 --cov-mode 0`: 167 clusters (0.7: 1,308). By best step: ferroxidase_fet3 132, laccase_abr2 31, mco_abr1 3, laccase_diphenol 1 |
| Representatives | all 167 (Ascomycota 115, Basidiomycota 16, Mucoromycota 26, Chytridiomycota 10) |
| Leaves | 197 = 13 references + 7 decoys + 10 named + 167 representatives |
| Alignment | mafft 7.505 `--auto`, 2,694 columns; clipkit `gappy -g 0.9`: 957 columns, 55.01% gaps (smart-gap, the default: 2,090 columns, 77.28% gaps; not used). PROPOSED deviation. |
| Search | raxml-ng 2.0.4, LG+G4, alpha 1.7411, 2 parsimony starts, 8 threads; log-likelihood -160,415.62; 780.6 s |
| Bootstrap | **NNI** (`--opt-topology nni`), 100 replicates (25 array tasks of 4, 1 thread each, 155 to 214 s per task; job 32510618); `support_bootstrap_nni.raxml.supportFBP` and `.supportTBE`. |

- Every domain is in a cluster whose representative is a leaf (47,219 of 47,219). The 167 representatives are the whole cluster set, not a sample (`joint_report/sampling_check.tsv`).
- Nearest labelled leaf of each representative: median patristic distance 3.84, quartiles 1.38 and 4.59, maximum 6.15.

## 4. Targets and placement (MEASURED; epa-ng all placements; `--min-lwr 0.5`)

| Step | References isolated | Smallest side | Target leaves | Composition |
|---|---|---|---|---|
| ferroxidase_fet3 | **no** | 60 | none | holds mco_abr1 references, decoy G2WRK6, named W3X7K0 |
| laccase_abr2 | yes | 1 | 6 | 1 reference, 5 representatives |
| mco_abr1 | yes | 4 | 7 | 2 references, 5 representatives |
| laccase_diphenol | yes | 4 | 4 | 3 references, 1 representative |

The targets share 0 leaves.

| Step | Rows | Target | Other side | Unassigned | Genomes with a hit | Genomes with an assigned protein |
|---|---|---|---|---|---|---|
| laccase_abr2 | 9,631 | 2,023 (21.0%) | 7,563 | 45 | 4,923 (21.1%) | 1,877 (8.0%) |
| mco_abr1 | 1,918 | 1,915 (99.8%) | 3 | 0 | 1,897 (8.1%) | 1,895 (8.1%) |
| laccase_diphenol | 402 | 402 (100%) | 0 | 0 | 215 (0.9%) | 215 (0.9%) |
| ferroxidase_fet3 | 35,539 | no clade | | | 20,672 (88.4%, step 4) | not assigned |

(`joint_report/calls_per_step.tsv`; genomes of 23,376.)

Where the Fet3 hits lie (`joint_report/hit_pattern_vs_target.tsv`; 35,539 proteins): 254 that also hit `mco_abr1` and 190 that hit only `ferroxidase_fet3` lie in the `mco_abr1` target (444 of 35,539, 1.2%); 35,095 lie in no target. So the Fet3 proteins sit outside the three melanin regions apart from 444 near the ABR1 references. Sordariomycetes: `laccase_abr2` hits in 1,429 of 5,981 genomes but assigned in 6; Eurotiomycetes: 2,944 of 3,201 hit and 1,866 assigned (`genomes_by_class.tsv`).

## 5. NNI bootstrap stability of the clade rule (MEASURED, `bootstrap_nni/stability.tsv`; 100 NNI trees; the last line of the tool output belongs to the PKS tree)

| Step | Replicate trees with a target | Target leaf set equals the best-tree target |
|---|---|---|
| ferroxidase_fet3 | 2 of 100 | 0 of 100 |
| laccase_abr2 | 100 of 100 | 51 of 100 |
| mco_abr1 | 100 of 100 | 15 of 100 |
| laccase_diphenol | 100 of 100 | 52 of 100 |

The NNI search is less thorough than the standard search (REPORTED for the PKS tree: relative RF 0.11 to 0.13 between standard and NNI trees; not measured here).

## 6. Timing (MEASURED)

| Stage | Time | Resources |
|---|---|---|
| Union and merge | seconds | login shell |
| Extraction (job 32510152) | 4 min 27 s | 8 CPUs |
| Prepare: mafft, clipkit, raxml-ng, clades (job 32510295) | 15 min 8 s; raxml-ng 780.6 s | 8 CPUs |
| Placement (job 32510778, rerun after the leftover-chunk fix) | 7 min 22 s, max RSS 0.99 GB | 8 CPUs |
| NNI bootstrap, 100 replicates (job 32510618) | 155 to 214 s per task of 4 replicates | 25 tasks x 1 CPU |

## 7. Not done / open decisions

- A higher identity (0.7: 1,308 clusters, cap 300) for finer sampling of the melanin steps.
- `ferroxidase_fet3` stays "family present". A variant target (for example the Fet3-only side) is not defined.
- The effect of the 6 changed genomes is not measured.
- Owner: label for `laccase_abr2` (target holds 21.0% of hits), and whether the 444 Fet3 hits near ABR1 should be counted as MCO-ABR1 type.

## Update (owner decisions of 2026-11-27, later)

- `laccase_abr2` keeps its target label. The 444 Fet3 hits near ABR1 do not count as MCO-ABR1 type; `ferroxidase_fet3` stays "family present" (`step_labels.tsv`).
- This 0.5 tree is kept as a record. The tree at 0.7 identity is in `2026-11-27-ros-metal-placement-mco-joint-id07.md`.

## Update (owner decision 3, later 2026-11-27)

The 0.7 tree (`2026-11-27-ros-metal-placement-mco-joint-id07.md`) is carried forward. **This 0.5 tree is record only** (`step_labels.tsv`, status "RECORD ONLY").
