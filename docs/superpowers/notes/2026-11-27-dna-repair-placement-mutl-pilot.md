---
title: "DNA repair census, step 5 pilot: MutL family joint tree (mlh1, mlh2, mlh3, pms2)"
subtitle: "PROVISIONAL. 4 steps, 68,878 proteins, 407 leaves. Pilot of the DNA repair placement run."
date: 2026-11-27
author: "Stajich Lab (curation agent, branch pathway-census-dnarepair)"
---

::: {.callout-important}
## Status and limits

- All results are PROVISIONAL (`verified: false`). Labels: MEASURED = read from a file or log named here; PROPOSED = a choice; UNVERIFIED = not checked.
- The rows are HMM hits at the rule floors of `min_scores.combined.PROVISIONAL.tsv`. A "target" is a tree region bounded by the references of the other steps on this tree (7 labelled leaves). It is not an ortholog set and not a function call.
- Only the references are labelled. There is no outgroup, no decoy and no named leaf. The tree is unrooted.
- **`mlh2` has one reference** (Q07980, *S. cerevisiae* Mlh2). Its target is a region around one leaf.
- Sampling: 400 of 1,694 clusters (23.6%) are leaves. 100 per step. Domains in the clusters of the drawn representatives: see section 3.
- Bootstrap: 50 NNI replicates (owner answer). A replicate-tree target is reported by its existence and by the Jaccard index of its leaf set with the best-tree target. The leaf sets are not identical.
:::

Record: `analysis/pathway_census/results/step5/dna_repair/mutl/` (git-ignored; small tables force-added). Code: `curation_scripts/dna_repair_placement/`. Plan and grouping: `2026-11-27-dna-repair-placement-plan.md`.

## 1. Steps and candidate set (MEASURED)

| Step | Rows (merged set v2) | Floor |
|---|---|---|
| mlh1 | 22,571 | 337.9 |
| mlh2 | 16,600 | 71.2 |
| mlh3 | 55,482 | 83.5 |
| pms2 | 23,790 | 205.5 |

Union 68,878 proteins: 26,589 hit 1 step, 35,013 hit 2 steps, 7,276 hit 3 steps (`results/search/dr_mutl_union/union_summary.json`). Domains: 68,822 of 68,878 cut (56 failures, 0.08%): 21 `protein_file_missing`, 11 `id_not_in_protein_file`, 24 `bad_coordinates` (alignment outside the protein; the search file and the extraction file disagree for these proteins; cause not checked, UNVERIFIED).

References (7, cut to their own step HMM domain, `inputs_mutl/refs_*.cut.tsv`): mlh1 P38920, Q9P7W6; mlh2 Q07980; mlh3 Q12083, Q9UHC1 (human MLH3, 1,453 residues); pms2 P14242 (Pms1), P54280. 11 parked steps and their references are not used.

## 2. Tree (MEASURED)

| Item | Value |
|---|---|
| Clusters | mmseqs2 17-b804f, 0.5 identity, coverage 0.8: 1,694 clusters. By best step of the cluster representative: mlh3 786, pms2 504, mlh2 234, mlh1 170 |
| Representatives | cap 400, step-stratified: 100 per step (mlh1 100 of 170, mlh2 100 of 234, mlh3 100 of 786, pms2 100 of 504). 16 phyla in the clusters |
| Leaves | 407 = 7 references + 400 representatives |
| Alignment | mafft 7.505 `--auto`: 3,621 columns, 87.7% gaps |
| Trim | clipkit 1.3.0 `gappy -g 0.9`: 1,000 columns, 62.0% gaps |
| ML tree | raxml-ng 2.0.4, LG+G4, alpha 1.6376, 2 parsimony starts, seed 1, 4 threads and 2 workers: log-likelihood -282,778.09, 3,702.7 s |
| Bootstrap | `--bootstrap --opt-topology nni`, 50 replicates, 25 array tasks of 2 replicates, 1 thread each, 177 to 328 s per task (about 110 s per replicate) |

## 3. Targets (MEASURED, `clade_report.json`, `target_overlap.tsv`)

| Step | References | Smallest side with the references | Target leaves | References and representatives in the target | NNI replicate trees with a target | Median Jaccard with the best-tree target |
|---|---|---|---|---|---|---|
| mlh1 | 2 | 33 | 65 | 2 and 63 | 50 of 50 | 0.98 |
| mlh2 | 1 | 1 | 91 | 1 and 90 | 50 of 50 | 0.88 |
| mlh3 | 2 | 85 | 155 | 2 and 153 | 48 of 50 | 0.95 |
| pms2 | 2 | 80 | 96 | 2 and 94 | 50 of 50 | 0.87 |

The four targets share 0 leaves. They cover 407 of 407 leaves (65 + 91 + 155 + 96). The leaf sets of the replicate trees equal the best-tree target in 13 (mlh1), 0 (mlh2), 0 (mlh3) and 1 (pms2) of 50 trees. The boundary leaves move. The existence of a target and the large overlap are stable; the exact leaf set is not.

## 4. Placement and counts (MEASURED, `joint_report/calls_per_step.tsv`)

Placement: `hmmbuild --symfrac 0`, `hmmalign` of 68,822 domains, epa-ng 0.3.8 `--filter-acc-lwr 0.999 --filter-max 10000`, `upo_place assign --min-lwr 0.5 --max-pendant 1.0`, `assign_steps --min-support 0.5`. Job 32511713: 13 min 35 s, 8 CPUs, MaxRSS 2.08 GB.

Denominator: proteins with a row of the step. Genomes: 23,376.

| Step | Proteins with a row | In the target | Other side | Unassigned | Not extracted | Genomes with a row | Genomes with a protein in the target |
|---|---|---|---|---|---|---|---|
| mlh1 | 22,571 | 22,485 (99.6%) | 76 | 0 | 10 | 21,959 (93.9%) | 21,885 (93.6%) |
| mlh2 | 16,600 | 8,121 (48.9%) | 8,467 | 0 | 12 | 12,656 (54.1%) | 7,941 (34.0%) |
| mlh3 | 55,482 | 12,368 (22.3%) | 43,064 | 1 | 49 | 22,823 (97.6%) | 12,011 (51.4%) |
| pms2 | 23,790 | 23,685 (99.6%) | 89 | 0 | 16 | 22,547 (96.5%) | 22,462 (96.1%) |

Where the proteins of the two priority steps lie (`hit_pattern_vs_target.tsv`, denominator: proteins with a row of the step):

- `mlh3` (55,482): 22,609 in the `mlh1` target, 18,566 in the `pms2` target, 12,368 in the `mlh3` target, 1,766 in the `mlh2` target, 173 in no target.
- `mlh2` (16,600): 8,121 in the `mlh2` target, 7,805 in the `pms2` target, 618 in the `mlh1` target, 14 in the `mlh3` target, 42 in no target.

Proteins in the target of more than one step: 0 of 68,822.

## 5. Reading

- Both priority steps can now be read. After placement, `mlh3` is a call for 12,368 proteins (22.3% of its rows) in 12,011 genomes (51.4%), not for 22,823 genomes (97.6%). `mlh2` is a call for 8,121 proteins (48.9%) in 7,941 genomes (34.0%), not for 12,656 genomes (54.1%).
- `mlh1` and `pms2` rows are almost all in their own target (99.6% each), so the high overlaps of the HMM hits are the `mlh3` and `mlh2` HMMs hitting `mlh1` and `pms2` proteins.
- Label (PROPOSED rule in `dr_summary.py`): all four steps have a target that exists in at least 96% of the NNI trees and holds at most 38% of the leaves. They are labelled `target`, not "family present". The `mlh2` target rests on one reference. UNVERIFIED that the 90 representatives in it are Mlh2 orthologs.
- Distances (`joint_report/labelled_distances.tsv`): the references of different steps are 1.76 (Pms1 to Mlh2-type) to 3.95 substitutions per site apart. The alignment is deep. Support of the target edges over the 50 NNI trees (MEASURED, `bootstrap_nni/support_nodes.tsv`): FBP (percent) mlh1 32.0, mlh2 0.0, mlh3 0.0, pms2 2.0, all references 0.0; TBE (0 to 1) mlh1 0.986, mlh2 0.932, mlh3 0.865, pms2 0.873, all references 0.747. FBP is low because the exact bipartition rarely repeats in 400-leaf trees; TBE is high. The exact target edges are not repeated, the neighbourhoods are.

## 6. Timing and sizes (MEASURED)

| Stage | Time | Resources |
|---|---|---|
| Candidate folders, inputs (`dr_inputs.py`) | 16 s | login shell |
| Extraction, 68,878 rows, 23,039 genomes | 5 min 13 s | 8 CPUs, MaxRSS 0.23 GB |
| Cluster | 33 s | 4 CPUs |
| Representatives, alignment | 100 s | 4 CPUs |
| Trim and ML tree | 3,718 s | 4 CPUs, job MaxRSS 0.97 GB |
| Prepare job total | 1 h 4 min 24 s (job 32510366) | 4 CPUs |
| NNI bootstrap, 50 replicates | about 90 CPU minutes; 25 tasks of 177 to 328 s | 1 CPU each |
| Placement | 13 min 35 s (job 32511713) | 8 CPUs, MaxRSS 2.08 GB |

Memory requests of 24 to 32 GB were larger than needed (MaxRSS 0.2 to 2.1 GB). No job waited on `AssocGrpMemLimit` in this pilot.

## 7. Deviations from the ROS and metal method (PROPOSED)

Cap 400 for a 4-step tree; references cut to the domain; NNI bootstrap with 50 replicates; no outgroup, decoy or named leaf; unrooted tree. Trim `gappy -g 0.9` (as the owner kept it for large trees).

## 8. Not done here

- More than 50 replicates; a second tree with other sampling.
- A check of the 24 `bad_coordinates` extraction failures.
- No tblastn absence check. No step call: a protein outside every target is not called.
