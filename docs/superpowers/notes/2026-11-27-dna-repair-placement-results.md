---
title: "DNA repair census, step 5 placement: 18 joint trees, 54 of 81 steps"
subtitle: "PROVISIONAL. 1,120,310 proteins placed. 46 steps have a target, 8 steps are labelled family present, 27 steps are not placed (owner decision)."
date: 2026-11-27
author: "Stajich Lab (curation agent, branch pathway-census-dnarepair)"
---

::: {.callout-important}
## Status and limits

- All results are PROVISIONAL (`verified: false`). Labels: MEASURED = read from a file or log named here; PROPOSED = a choice; UNVERIFIED = not checked.
- Candidate set: merged v2 (`2026-11-27-dna-repair-merged-candidate-set.md`). Rows are HMM hits at the rule floors. A "target" is a tree region bounded by the references of the other steps on the same tree. It is not an ortholog set and not a function call.
- Labelled leaves are the step references only. No decoy, no named leaf, no outgroup. The trees are unrooted.
- **27 of 81 steps are not placed.** They have no sibling step, so a one-step tree has no boundary (section 6). Owner decision needed.
- One ML tree per family (2 parsimony starts, seed 1). 50 NNI bootstrap replicates. The exact leaf set of a target changes between replicate trees; the existence of a target is stable for most steps (section 4).
- Sampling: 229 to 500 representatives per tree. The clusters at 0.5 identity number 229 to 1,858 per tree. Most clusters have no leaf (section 2).
- No tblastn absence check. A protein outside every target is not called.
:::

Plan and grouping: `2026-11-27-dna-repair-placement-plan.md`. Pilot: `2026-11-27-dna-repair-placement-mutl-pilot.md`. Record: `analysis/pathway_census/results/step5/dna_repair/<tree>/` (git-ignored; small tables force-added). Code: `curation_scripts/dna_repair_placement/`.

## 1. Method (MEASURED, same for all 18 trees)

Extraction of one domain per protein (HMM alignment plus 20 residues); mmseqs2 17-b804f `easy-cluster --min-seq-id 0.5 -c 0.8 --cov-mode 0`; step-stratified representatives (cap = max(300, 100 x steps), phylum-stratified inside a step, seed 1); mafft 7.505 `--auto`; clipkit 1.3.0 `gappy -g 0.9`; raxml-ng 2.0.4 LG+G4, `pars{2}`, 4 threads and 2 workers; bootstrap `--bootstrap --opt-topology nni`, 50 replicates; `hmmbuild --symfrac 0`, `hmmalign`, epa-ng 0.3.8 `--filter-acc-lwr 0.999 --filter-max 10000`; `upo_place assign --min-lwr 0.5 --max-pendant 1.0`; `assign_steps --min-support 0.5`. Target rule: largest tree side with all references of the step and no reference of another step.

Deviations from the ROS and metal runs (PROPOSED): the cap grows with the number of steps (trees with 4 steps: 400; 5 steps: 500); references are cut to the domain; the draw is step-stratified on every tree; NNI bootstrap; no outgroup, no decoy, no named leaf.

## 2. Trees, sizes and timings (MEASURED, `tree_timing.PROVISIONAL.tsv`)

| Tree | Steps | Proteins (union) | Domains cut | Clusters at 0.5 | Leaves (refs + reps) | Trim columns, gaps | Prepare job (4 CPUs) | Placement (8 CPUs) | MaxRSS of placement |
|---|---|---|---|---|---|---|---|---|---|
| mutl (pilot) | mlh1, mlh2, mlh3, pms2 | 68,878 | 68,822 | 1,694 | 407 (7 + 400) | 1,000, 62.0% | 1 h 04 min | 13 min 35 s | 2.1 GB |
| muts | msh1, msh2, msh3, msh6 | 86,523 | 86,473 | 708 | 410 (12 + 398) | 1,382, 54.9% | 1 h 54 min | 31 min 01 s | 3.1 GB |
| reca | rad51, dmc1, rad55, rad57 | 68,236 | 68,207 | 1,468 | 411 (11 + 400) | 489, 63.1% | 40 min | 6 min 11 s | 1.1 GB |
| rad52 | rad52, rad59 | 27,073 | 27,063 | 711 | 306 (6 + 300) | 561, 59.6% | 30 min | 2 min 51 s | 0.9 GB |
| snf2 | rad54, rdh54, rad16_ggr, rad5, csb | 101,734 | 101,653 | 658 | 513 (13 + 500) | 1,329, 63.0% | 2 h 27 min | 25 min 39 s | 3.9 GB |
| uvrd | srs2, fbh1 | 23,204 | 23,194 | 628 | 303 (3 + 300) | 848, 59.6% | 42 min | 3 min 25 s | 1.1 GB |
| sf2hel | blm, xpb, xpd, fancm | 69,743 | 69,710 | 679 | 413 (13 + 400) | 1,245, 69.9% | 1 h 39 min | 19 min 15 s | 2.3 GB |
| photolyase | cpd_photolyase, photolyase_64, cry_dash | 43,244 | 43,237 | 498 | 310 (10 + 300) | 850, 55.5% | 42 min | 7 min 16 s | 1.2 GB |
| xpg_nuc | fen1, xpg, exo1 | 70,700 | 70,622 | 588 | 308 (9 + 299) | 1,084, 67.1% | 52 min | 12 min 27 s | 2.0 GB |
| ercc4 | xpf, mus81, ercc1 | 58,825 | 58,791 | 831 | 310 (10 + 300) | 1,186, 63.2% | 48 min | 12 min 19 s | 1.9 GB |
| hhgpd | nthl1, ogg1, mutyh, alka | 69,228 | 69,176 | 870 | 411 (11 + 400) | 618, 60.7% | 42 min | 7 min 36 s | 1.4 GB |
| udg | ung, tdg | 37,253 | 37,234 | 374 | 304 (4 + 300) | 481, 58.5% | 24 min | 3 min 00 s | 0.7 GB |
| ligase | lig1, lig4 | 44,520 | 44,496 | 415 | 307 (7 + 300) | 1,208, 51.0% | 64 min | 11 min 07 s | 1.8 GB |
| ku | ku70, ku80 | 45,373 | 45,356 | 1,221 | 309 (9 + 300) | 974, 53.5% | 44 min | 9 min 13 s | 1.4 GB |
| yfam | rev1, polh, polk | 63,188 | 63,153 | 952 | 306 (6 + 300) | 949, 62.7% | 44 min | 8 min 39 s | 1.5 GB |
| chek | chek2, dun1, chek1 | 180,217 | 180,029 | 1,858 | 307 (7 + 300) | 821, 64.6% | 40 min | 19 min 00 s | 3.5 GB |
| pikk | atr, atm | 44,014 | 43,961 | 1,234 | 309 (9 + 300) | 3,530, 53.1% | 2 h 47 min | 54 min 58 s | 4.3 GB |
| mgmt_atl | mgmt, atl | 18,357 | 18,352 | 229 | 235 (6 + 229) | 264, 52.5% | 7 min | 1 min 14 s | 0.4 GB |

Totals (MEASURED): 1,120,310 proteins, 1,119,529 domains placed, 781 extraction failures (0.07%), 6,179 leaves. Sum of the prepare jobs: 18.5 h of 4 CPUs. Extraction took 4.5 to 8.4 min per tree on 4 CPUs (8.4 min for `ligase`), 5.2 min for the pilot on 8 CPUs. Bootstrap tasks (5 replicates each, 1 CPU) took 69 to 1,274 s; the pilot used 2 replicates per task. Memory requests were 16 to 32 GB; MaxRSS was 0.2 to 4.3 GB. No job failed. No job waited on `AssocGrpMemLimit`.

Extraction failures (781) are rows whose protein file is missing, whose id is not in the file, or whose alignment coordinates lie outside the protein (the search and the extraction disagree for these proteins; the cause was not checked, UNVERIFIED). They are counted as "not extracted" and are not called.

The representatives are a small part of the clusters. A step with more clusters than its share is under-sampled: for example `mlh3` has 786 clusters and 100 leaves in the pilot. The proteins of the other clusters are placed next to the nearest leaf by epa-ng.

## 3. Placement per step (MEASURED, `step_calls.PROVISIONAL.tsv`)

Denominators: rows = proteins with a row of the step; genomes = 23,376. "Other side" = placed outside the target of the step. TBE = transfer bootstrap support of the target edge in the best tree, over 50 NNI trees. Label A = target holds more than 90% of the tree leaves. Label B = no clade (the references of two steps are not separated). Label C = the leaf set of the target changes between replicates (median Jaccard below 0.5). Label D = fewer than half of the proteins in the target are exclusive to the step (they are also in the target of a sibling step, section 3a).

| Tree | Step | Rows | In target | Other side | Unassigned | Not extracted | Genomes with a row | Genomes with a protein in target | Target / tree leaves | NNI trees with target | TBE | Label |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| mutl | mlh1 | 22,571 | 22,485 (99.6%) | 76 | 0 | 10 | 21,959 (93.9%) | 21,885 (93.6%) | 65 / 407 | 50/50 | 0.99 | target |
| mutl | mlh2 | 16,600 | 8,121 (48.9%) | 8,467 | 0 | 12 | 12,656 (54.1%) | 7,941 (34.0%) | 91 / 407 | 50/50 | 0.93 | target |
| mutl | mlh3 | 55,482 | 12,368 (22.3%) | 43,064 | 1 | 49 | 22,823 (97.6%) | 12,011 (51.4%) | 155 / 407 | 48/50 | 0.87 | target |
| mutl | pms2 | 23,790 | 23,685 (99.6%) | 89 | 0 | 16 | 22,547 (96.5%) | 22,462 (96.1%) | 96 / 407 | 50/50 | 0.87 | target |
| muts | msh1 | 19,023 | 18,975 (99.7%) | 37 | 0 | 11 | 18,594 (79.5%) | 18,547 (79.3%) | 100 / 410 | 50/50 | 0.84 | target |
| muts | msh2 | 23,313 | 23,261 (99.8%) | 41 | 0 | 11 | 22,594 (96.7%) | 22,545 (96.4%) | 179 / 410 | 50/50 | 0.56 | target, C |
| muts | msh3 | 23,594 | 22,485 (95.3%) | 1,088 | 0 | 21 | 22,167 (94.8%) | 21,981 (94.0%) | 93 / 410 | 49/50 | 0.96 | target |
| muts | msh6 | 21,599 | 21,533 (99.7%) | 53 | 0 | 13 | 21,095 (90.2%) | 21,036 (90.0%) | 38 / 410 | 50/50 | 0.99 | target |
| reca | dmc1 | 10,899 | 10,836 (99.4%) | 51 | 6 | 6 | 10,439 (44.7%) | 10,381 (44.4%) | 4 / 411 | 49/50 | 0.96 | target |
| reca | rad51 | 20,065 | 18,502 (92.2%) | 31 | 1,527 | 5 | 19,561 (83.7%) | 18,056 (77.2%) | 6 / 411 | 49/50 | 0.99 | target |
| reca | rad55 | 29,243 | 18,196 (62.2%) | 11,030 | 3 | 14 | 19,040 (81.5%) | 17,188 (73.5%) | 229 / 411 | 45/50 | 0.89 | target |
| reca | rad57 | 16,624 | 16,585 (99.8%) | 33 | 1 | 5 | 16,189 (69.3%) | 16,152 (69.1%) | 170 / 411 | 43/50 | 0.87 | target |
| rad52 | rad52 | 22,321 | 22,313 (100.0%) | 0 | 0 | 8 | 21,565 (92.3%) | 21,558 (92.2%) | 305 / 306 | 50/50 | | family present (A) |
| rad52 | rad59 | 16,267 | 7,199 (44.3%) | 9,062 | 0 | 6 | 15,517 (66.4%) | 6,835 (29.2%) | 192 / 306 | 50/50 | 0.74 | family present (D) |
| snf2 | csb | 18,346 | 18,310 (99.8%) | 27 | 0 | 9 | 17,931 (76.7%) | 17,898 (76.6%) | 31 / 513 | 50/50 | 0.94 | target |
| snf2 | rad16_ggr | 23,658 | 23,568 (99.6%) | 60 | 0 | 30 | 22,780 (97.5%) | 22,699 (97.1%) | 91 / 513 | 50/50 | 0.95 | target |
| snf2 | rad5 | 21,237 | 21,165 (99.7%) | 59 | 0 | 13 | 20,711 (88.6%) | 20,643 (88.3%) | 125 / 513 | 50/50 | 0.78 | target |
| snf2 | rad54 | 22,420 | 22,331 (99.6%) | 69 | 0 | 20 | 21,919 (93.8%) | 21,834 (93.4%) | 14 / 513 | 50/50 | 0.94 | target |
| snf2 | rdh54 | 38,256 | 15,912 (41.6%) | 22,315 | 0 | 29 | 22,379 (95.7%) | 15,403 (65.9%) | 108 / 513 | 41/50 | 0.93 | target |
| uvrd | fbh1 | 12,865 | 1,921 (14.9%) | 10,938 | 0 | 6 | 12,074 (51.7%) | 1,756 (7.5%) | 159 / 303 | 50/50 | 0.75 | family present (D) |
| uvrd | srs2 | 21,359 | 21,352 (100.0%) | 0 | 0 | 7 | 20,619 (88.2%) | 20,612 (88.2%) | 302 / 303 | 50/50 | | family present (A) |
| sf2hel | blm | 103 | 100 (97.1%) | 3 | 0 | 0 | 103 (0.4%) | 100 (0.4%) | 37 / 413 | 50/50 | 0.64 | target |
| sf2hel | fancm | 22,700 | 22,633 (99.7%) | 57 | 0 | 10 | 21,991 (94.1%) | 21,928 (93.8%) | 136 / 413 | 50/50 | 0.93 | target |
| sf2hel | xpb | 26,654 | 26,548 (99.6%) | 89 | 0 | 17 | 23,061 (98.7%) | 22,999 (98.4%) | 141 / 413 | 50/50 | 0.91 | target |
| sf2hel | xpd | 20,286 | 18,366 (90.5%) | 1,914 | 0 | 6 | 19,872 (85.0%) | 18,012 (77.1%) | 17 / 413 | 50/50 | 0.33 | target, C |
| photolyase | cpd_photolyase | 19,846 | 19,834 (99.9%) | 10 | 0 | 2 | 16,613 (71.1%) | 16,602 (71.0%) | 159 / 310 | 50/50 | 0.79 | target |
| photolyase | cry_dash | 23,295 | 11,774 (50.5%) | 11,517 | 0 | 4 | 14,276 (61.1%) | 10,981 (47.0%) | 96 / 310 | 50/50 | 0.95 | target |
| photolyase | photolyase_64 | 10,617 | 10,579 (99.6%) | 36 | 0 | 2 | 10,334 (44.2%) | 10,296 (44.0%) | 55 / 310 | 50/50 | 0.98 | target |
| xpg_nuc | exo1 | 24,354 | 24,332 (99.9%) | 12 | 1 | 9 | 22,124 (94.6%) | 22,104 (94.6%) | 196 / 308 | 50/50 | 0.97 | target |
| xpg_nuc | fen1 | 22,938 | 20,645 (90.0%) | 82 | 2,205 | 6 | 22,287 (95.3%) | 20,128 (86.1%) | 9 / 308 | 50/50 | 1.00 | target |
| xpg_nuc | xpg | 23,408 | 23,273 (99.4%) | 18 | 54 | 63 | 22,580 (96.6%) | 22,455 (96.1%) | 103 / 308 | 50/50 | 0.98 | target |
| ercc4 | ercc1 | 21,748 | 21,543 (99.1%) | 200 | 0 | 5 | 21,078 (90.2%) | 20,880 (89.3%) | 84 / 310 | 49/50 | 0.96 | target |
| ercc4 | mus81 | 14,431 | 14,408 (99.8%) | 11 | 1 | 11 | 14,139 (60.5%) | 14,116 (60.4%) | 140 / 310 | 49/50 | 0.84 | target |
| ercc4 | xpf | 22,646 | 22,568 (99.7%) | 60 | 0 | 18 | 21,920 (93.8%) | 21,847 (93.5%) | 86 / 310 | 47/50 | 0.89 | target |
| hhgpd | alka | 21,829 | 21,757 (99.7%) | 61 | 0 | 11 | 20,939 (89.6%) | 20,872 (89.3%) | 128 / 411 | 50/50 | 0.76 | target |
| hhgpd | mutyh | 3,162 | 3,130 (99.0%) | 29 | 0 | 3 | 3,059 (13.1%) | 3,031 (13.0%) | 130 / 411 | 50/50 | 0.68 | target |
| hhgpd | nthl1 | 23,925 | 23,843 (99.7%) | 59 | 0 | 23 | 21,514 (92.0%) | 21,439 (91.7%) | 79 / 411 | 48/50 | 0.92 | target |
| hhgpd | ogg1 | 20,312 | 20,243 (99.7%) | 54 | 0 | 15 | 19,771 (84.6%) | 19,709 (84.3%) | 73 / 411 | 50/50 | 0.96 | target |
| udg | tdg | 15,618 | 15,611 (100.0%) | 1 | 0 | 6 | 14,802 (63.3%) | 14,795 (63.3%) | 270 / 304 | 50/50 | 0.78 | target |
| udg | ung | 21,635 | 21,576 (99.7%) | 45 | 1 | 13 | 20,795 (89.0%) | 20,742 (88.7%) | 52 / 304 | 50/50 | 0.88 | target |
| ligase | lig1 | 22,369 | 22,288 (99.6%) | 65 | 0 | 16 | 21,806 (93.3%) | 21,729 (93.0%) | 45 / 307 | 50/50 | 0.82 | target |
| ligase | lig4 | 22,151 | 22,143 (100.0%) | 0 | 0 | 8 | 21,547 (92.2%) | 21,539 (92.1%) | 296 / 307 | 50/50 | 1.00 | family present (A) |
| ku | ku70 | 22,776 | 22,741 (99.8%) | 28 | 0 | 7 | 22,100 (94.5%) | 22,068 (94.4%) | 172 / 309 | 50/50 | 0.99 | target |
| ku | ku80 | 22,597 | 22,550 (99.8%) | 37 | 0 | 10 | 21,751 (93.0%) | 21,709 (92.9%) | 157 / 309 | 50/50 | 0.93 | target |
| yfam | polh | 23,783 | 23,727 (99.8%) | 49 | 0 | 7 | 22,177 (94.9%) | 22,127 (94.7%) | 136 / 306 | 50/50 | 0.77 | target |
| yfam | polk | 16,767 | 16,692 (99.6%) | 73 | 0 | 2 | 16,228 (69.4%) | 16,157 (69.1%) | 60 / 306 | 50/50 | 0.96 | target |
| yfam | rev1 | 22,638 | 22,566 (99.7%) | 46 | 0 | 26 | 22,002 (94.1%) | 21,935 (93.8%) | 110 / 306 | 50/50 | 0.84 | target |
| chek | chek1 | 20,335 | 20,327 (100.0%) | 2 | 0 | 6 | 19,689 (84.2%) | 19,681 (84.2%) | 222 / 307 | 50/50 | 0.68 | target |
| chek | chek2 | 135,406 | no clade | | | | 23,065 (98.7%) | | none / 307 | 0/50 | | family present (B) |
| chek | dun1 | 48,424 | 5,549 (11.5%) | 42,808 | 0 | 67 | 22,487 (96.2%) | 5,328 (22.8%) | 17 / 307 | 50/50 | 0.95 | target |
| pikk | atm | 22,243 | 22,218 (99.9%) | 1 | 0 | 24 | 21,493 (91.9%) | 21,468 (91.8%) | 200 / 309 | 49/50 | 0.82 | target |
| pikk | atr | 21,771 | 21,727 (99.8%) | 15 | 0 | 29 | 21,178 (90.6%) | 21,135 (90.4%) | 157 / 309 | 49/50 | 0.99 | target |
| mgmt_atl | atl | 14,170 | 14,146 (99.8%) | 22 | 0 | 2 | 13,822 (59.1%) | 13,806 (59.1%) | 97 / 235 | 50/50 | 0.75 | family present (D) |
| mgmt_atl | mgmt | 4,187 | 4,184 (99.9%) | 0 | 0 | 3 | 4,032 (17.2%) | 4,029 (17.2%) | 232 / 235 | 50/50 | 0.52 | family present (A) |

Counts: 46 steps are labelled `target` (2 of them with flag C), 4 steps `family present (A)`, 1 step `family present (B)`, 3 steps `family present (D)`. The label rule (PROPOSED, `dr_summary.py`): `target` when the target exists in the best tree, holds at most 90% of the leaves, exists in at least 80% of the 50 NNI trees, and at least half of its proteins are exclusive to the step.

### 3a. Targets that overlap a sibling target (MEASURED, `step_exclusive.PROVISIONAL.tsv`, `target_overlap.tsv`)

The target rule (largest side with the references of the step and none of another step) does not give disjoint regions when a step has one reference. On 7 of 18 trees the targets of two steps share leaves. The other 11 trees have 0 shared leaves and 0 proteins in two targets.

| Tree | Pair | Leaves of each target | Shared leaves | Proteins in both targets |
|---|---|---|---|---|
| rad52 | rad52, rad59 | 305, 192 | 191 | 7,676 |
| uvrd | fbh1, srs2 | 159, 302 | 158 | 2,087 |
| mgmt_atl | atl, mgmt | 97, 232 | 94 | 14,073 |
| pikk | atm, atr | 200, 157 | 48 | 3,105 |
| udg | tdg, ung | 270, 52 | 18 | 1,712 |
| ligase | lig1, lig4 | 45, 296 | 34 | 466 |
| ku | ku70, ku80 | 172, 157 | 20 | 103 |

Rows in the target of the step, and of those the rows that are in no other step target (exclusive): `rad59` 7,199 and **0**; `fbh1` 1,921 and **0**; `atl` 14,146 and **96**; `rad52` 22,313 and 19,237; `srs2` 21,352 and 20,969; `ung` 21,576 and 19,868; `tdg` 15,611 and 15,607; `lig1` 22,288 and 22,286; `lig4` 22,143 and 21,679; `ku70` 22,741 and 22,681; `ku80` 22,550 and 22,507; `atr` 21,727 and 18,813; `atm` 22,218 and 22,027; `mgmt` 4,184 and 4,161. So for `rad59`, `fbh1` and `atl` the target is a neutral region inside the target of the sibling. Their placement does not separate them from `rad52`, `srs2` and `mgmt`. The proteins on the other side (`rad59` 9,062, `fbh1` 10,938) lie in the region of the sibling references.

## 4. The seven priority steps (MEASURED)

| Step | Tree | Rows | In own target | Genomes with a row | Genomes with a protein in target | Target leaves (refs) | NNI trees with target | TBE | Median Jaccard | Separable by placement |
|---|---|---|---|---|---|---|---|---|---|---|
| rdh54 | snf2 | 38,256 | 15,912 (41.6%) | 22,379 (95.7%) | 15,403 (65.9%) | 108 of 513 (2) | 41/50 | 0.93 | 0.97 | yes; target exists in 82% of replicates, near the 80% limit |
| mlh3 | mutl | 55,482 | 12,368 (22.3%) | 22,823 (97.6%) | 12,011 (51.4%) | 155 of 407 (2) | 48/50 | 0.87 | 0.95 | yes |
| fbh1 | uvrd | 12,865 | 1,921 (14.9%) | 12,074 (51.7%) | 1,756 (7.5%) | 159 of 303 (1) | 50/50 | 0.75 | 0.76 | **no**: 0 of the 1,921 target proteins are exclusive to `fbh1` (158 of 159 target leaves are also in the `srs2` target); 1 reference |
| rad59 | rad52 | 16,267 | 7,199 (44.3%) | 15,517 (66.4%) | 6,835 (29.2%) | 192 of 306 (1) | 50/50 | 0.74 | 0.81 | **no**: 0 of the 7,199 target proteins are exclusive to `rad59` (191 of 192 target leaves are also in the `rad52` target); 1 reference |
| mlh2 | mutl | 16,600 | 8,121 (48.9%) | 12,656 (54.1%) | 7,941 (34.0%) | 91 of 407 (1) | 50/50 | 0.93 | 0.88 | yes; 1 reference only |
| dun1 | chek | 48,424 | 5,549 (11.5%) | 22,487 (96.2%) | 5,328 (22.8%) | 17 of 307 (1) | 50/50 | 0.95 | 1.00 | partly: a 17-leaf target exists (1 reference); `chek2` has no clade, so the two cannot be compared |
| cry_dash | photolyase | 23,295 | 11,774 (50.5%) | 14,276 (61.1%) | 10,981 (47.0%) | 96 of 310 (3) | 50/50 | 0.95 | 0.91 | yes (0 shared leaves with the other two targets) |

Reading (labels MEASURED; the biological reading is UNVERIFIED): **4 of the 7 steps are separable by placement: `rdh54`, `mlh3`, `mlh2`, `cry_dash`. `dun1` is partly separable. `fbh1` and `rad59` are not.** For six of the seven steps, about half or more of the rows lie outside the own target (rdh54 58.4%, mlh3 77.7%, fbh1 85.1%, rad59 55.7%, mlh2 51.1%, dun1 88.5%, cry_dash 49.5% of the rows are on the other side). The row count of the HMM overstates presence in genomes: for `dun1` the genome share falls from 96.2% to 22.8%, for `mlh3` from 97.6% to 51.4%. For `fbh1` (51.7% to 7.5%) and `rad59` (66.4% to 29.2%) the remaining share is an upper bound, because the target proteins are also in the sibling target.

"Separable" means that a target exists in the best tree, holds at most 90% of the leaves, and exists in at least 80% of the replicate trees. It does not mean that the target is a set of orthologs. `mlh2` and `dun1` rest on one reference.

## 5. Other points (MEASURED unless marked)

- **`chek2`: the references are not isolated.** The smallest side that holds the three `chek2` references (P22216, Q09170, Q7SEK0) also holds the `dun1` reference P39009 and one more labelled leaf (`smallest_side_labelled_leaves` in `chek/clade_report.json`). The `chek2` HMM hit 135,406 proteins (5.87 per genome with a hit in step 4). No target is defined. Label: family present.
- **Targets that hold more than 90% of the leaves** (`rad52` 305 of 306, `srs2` 302 of 303, `lig4` 296 of 307, `mgmt` 232 of 235): on two-step trees where the sibling has a small target, the other step gets the rest of the tree. The call "in the target" says only that the protein is not in the region of the sibling. Label: family present.
- **Small targets** (`dmc1` 4 leaves, `rad51` 6, `fen1` 9, `rad54` 14, `xpd` 17, `dun1` 17): these steps are bounded by sibling references that sit close in the tree. `rad51` has 1,527 unassigned proteins (7.6% of its rows) and `fen1` 2,205 (9.6%): the best edge has an LWR below 0.5.
- **Label C.** `msh2` (median Jaccard 0.38, TBE 0.56) and `xpd` (0.26, TBE 0.33) have a target that exists in all 50 replicates but changes its leaf set. The proteins placed there are in the region of the references; the boundary is not stable.
- **`blm`** (floor unchanged, 103 rows, search hit only): 100 of 103 rows lie in the `blm` target of 37 leaves. The step has 4 references; the label is `target`. The step stays "search hit only" by owner decision (section 1 of the candidate-set note); 103 proteins is not a count of BLM orthologs. UNVERIFIED.
- **`xpb` at floor 100:** 26,548 of 26,654 rows (99.6%) lie in the `xpb` target (141 of 413 leaves), in 22,999 genomes (98.4% of 23,376). **`rad16_ggr` at floor 250:** 23,568 of 23,658 rows (99.6%) lie in its target (91 of 513 leaves), in 22,699 genomes (97.1%). Placement does not show that the new floors admit non-orthologs. It does not test proteins below the floors.
- **`rad54`** has 22,331 of 22,420 rows (99.6%) in its own target of 14 leaves; the 22,176 proteins that also hit `rdh54` are therefore mostly Rad54-type. `rdh54` keeps 15,912 of 38,256 rows.
- Genome class tables: `joint_report/genomes_by_class.tsv` in each tree folder (not summarised here).

## 6. Steps not placed: 27 (owner decision)

apex2, endo4, tdp1, mpg, alkb, uvde, polx, rev7, rad6, rad18, rev3, rad1, rad17, rpa1, topbp1, rfx, timeless, tipin, parp, ddb1, xpc, rad23, xpa, rad7_ggr, csa, mre11, rad50.

Each is the only step of its family in the set. With step references as the only labelled leaves, the target of a one-step tree is the whole tree. Options (PROPOSED): (a) use the curated decoys of `refs/*/decoys/` as bounding leaves, (b) label these steps "family present" by HMM hit only, (c) join related single steps by superfamily (for example `mre11` and `rad50` are not related; no useful join was found). Not run.

## 7. Open owner decisions

1. The 27 single-family steps (section 6).
2. Whether "target > 90% of leaves" (rad52, srs2, lig4, mgmt), the `chek2` no-clade case and the overlap label D (rad59, fbh1, atl) are labelled "family present" as proposed. A second reference for `rad59`, `fbh1` (a Fbh1 from another lineage) and `atl` would be needed to separate them from the sibling.
3. Whether a 80% replicate-existence threshold and a median Jaccard flag are the right stability rule. The pilot and 17 trees used 50 NNI replicates; 50 replicates give support in steps of 2%.
4. Whether to add references from other lineages for single-reference steps (`mlh2`, `rad59`, `fbh1`, `dun1`) and Ascomycota-only reference sets (UNVERIFIED how many of the 54 steps have Ascomycota references only; 56 of 81 do, REPORTED in step 2).
5. Whether the extraction failures (781 proteins) are checked.

## 8. Not done here

- No tblastn absence check; no gain or loss analysis; no step call (a placement is a region, not a call).
- No second tree per family; no larger representative cap; no outgroup variant (owner: none).
- The 27 steps of section 6.
- No check of proteins that are `other side` or `unassigned`.
- `step5_joint.py` was changed in this branch only: an unrooted tree is written when no labelled non-reference leaf exists (`ref.rooted.nwk` is then the unrooted tree).
