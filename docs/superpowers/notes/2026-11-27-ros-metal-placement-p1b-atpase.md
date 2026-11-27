---
title: "Census step 5, joint tree 3: P1B-type metal ATPase (cu_atpase_p1b, pca1_cd_atpase)"
subtitle: "Copper and cadmium P1B ATPases on one tree. PROVISIONAL."
date: 2026-11-27
---

::: {.callout-important}
## Status and limits

- All results are PROVISIONAL (`verified: false`). Labels: MEASURED = read from a file or log named here; REPORTED = from an earlier note; PROPOSED = a choice made here; UNVERIFIED = not checked.
- **`cu_atpase_p1b` has no target on this tree.** Its 4 references do not form a region free of the outgroups and the Pca1 reference. A variant with only one outgroup (KdpB) gave the same result. The label for this step stays "family present" (HMM hit).
- **The `pca1_cd_atpase` target is half of the tree** (153 of 311 leaves) and holds one reference (P38360). A call "in the target" means "on the same side of the tree as Pca1, not on the side of the four copper references and the outgroups". It is not a Cd-ATPase call.
- The references are far apart. Patristic distance between two fungal copper references is 1.65 to 3.25 substitutions per site; between a copper reference and the Pca1 reference 3.51 to 4.00 (MEASURED, `joint_report/labelled_distances.tsv`). The six outgroups are 2.41 to 4.60 from them. The tree does not resolve the base of the family.
- Only 300 of 727 clusters have a representative. Stability is low: 20 standard bootstrap replicates; the default rule gives a `cu_atpase_p1b` target in 3 of 20 and the same `pca1_cd_atpase` target in 0 of 20 (section 5).
- The 6 outgroups are themselves P1B ATPases of other kingdoms, apart from KdpB (a P-type K+ ATPase). This rule is PROPOSED and needs an owner decision (section 4).
- Target = tree region, not an ortholog set. No metal specificity is claimed.
:::

Record: `analysis/pathway_census/results/step5/ros_metal/p1b_joint/`. Code as in the note of joint tree 1 (`2026-11-27-ros-metal-placement-sod-fold.md`, section 9).

## 1. Steps and candidate set

| Step | Pathway | HMM length | min_score | Rows (MEASURED) |
|---|---|---|---|---|
| cu_atpase_p1b | copper | 1,122 | 496.5 | 46,534 |
| pca1_cd_atpase | heavy_metal_detox | 1,216 | 296.9 | 21,516 |

- Union 66,944 proteins: 65,838 with one step and 1,106 with both (MEASURED, `union_summary.json`; the same 1,106 as in the step 4 note, REPORTED). The best row of the 1,106 is the row with the higher raw score; the scales of the two HMMs differ, so the cut domain of these proteins comes from one of the two HMMs by that rule (PROPOSED, as in the PKS tree).
- Domains: 66,881 of 66,944 cut (63 failures). Cut length: median about 1,100 residues (from the extraction; not tabulated).

## 2. Leaves (MEASURED)

- References (5): cu_atpase_p1b P38995 (S. cerevisiae Ccc2), O59666 (S. pombe ccc2), Q4WQF3 (A. fumigatus ctpA), Q4WYE4 (A. fumigatus crpA); pca1_cd_atpase P38360 (S. cerevisiae Pca1).
- Decoys: none in the tree. The three decoys that are not references (P13586 Cal1, P05030 Pma1, P13587 Ena1) fail the screen: 70.8 to 81.8 bits on the `cu_atpase_p1b` HMM with coverage 0.127 to 0.347, and 23.7 to 38.0 bits on the `pca1_cd_atpase` HMM with coverage 0.12 to 0.205 (`inputs_p1b/screen_decoys.tsv`). So there is no P2-type or P3-type leaf in the tree.
- Named leaves: none. Of 563 distinct reviewed family entries (Pfam PF00122 and PF00702; 97 fungal and 600 non-fungal rows fetched on 2026-11-27, 563 distinct accessions), 29 pass the screen on the `cu_atpase_p1b` HMM. 3 of them score at or above the `cu_atpase_p1b` floor (935.5, 646.9, 646.9). No fungal entry is left below the floors.
- Outgroups (6, non-fungal only): Q9ZM69 (H. pylori CopA; 496.1 on the `cu_atpase_p1b` HMM, floor 496.5), P9WPT8 (M. tuberculosis CtpB; 464.4), P58414 (Listeria CadA; 371.6), A3BF39 (rice HMA2; 334.0), O32219 (B. subtilis CadA; 306.7), C3LF99 (B. anthracis KdpB; 187.1). Coverage of the HMM 0.502 to 0.635. Five of the six are P1B-type ATPases.

## 3. Clustering and sampling check

- mmseqs2 17-b804f, `--min-seq-id 0.5 -c 0.8 --cov-mode 0`: 727 clusters on 66,881 domains (MEASURED; other identities not run). By the melanin rule (lowest identity with at least 100 clusters, cap 300, phylum-stratified draw, seed 1): 300 drawn.

| Representative's best step | Clusters | Drawn | Domains in these clusters | Domains in clusters of the drawn representatives | Clusters with more than one best step |
|---|---|---|---|---|---|
| cu_atpase_p1b | 464 | 190 | 46,485 | 20,219 | 2 |
| pca1_cd_atpase | 263 | 110 | 20,396 | 14,911 | 0 |

(MEASURED, `joint_report/sampling_check.tsv`.) 35,130 of 66,881 domains (52.5%) are in a cluster whose representative is in the tree. By phylum the 727 clusters are: Ascomycota 457 (188 drawn), Basidiomycota 185 (76), Chytridiomycota 27 (11), Mucoromycota 18 (7), Kickxellomycota 8 (3), and 9 other phyla with 1 to 5 clusters each (`reps_by_phylum.tsv`). Nearest labelled leaf of each of the 300 representatives: median patristic distance 2.16, quartiles 1.51 and 2.95, maximum 9.79 (`joint_report/nearest_labelled.tsv`).

## 4. Outgroup rule (PROPOSED, owner decision needed)

Same rule as the SOD tree: non-fungal reviewed family members that pass the alignability screen and score below all floors; root at their MRCA for display. The target rule does not use the root. Here five of the six outgroups are P1B ATPases (Cu, Cd or Zn types), which are close relatives of the references, not an outside group. They sit among the fungal references.

- Variant tested (MEASURED, `variant_kdpb_only/`): only KdpB (C3LF99) as outgroup, the other five as unlabelled representatives. The smallest side with the 4 copper references still has 158 leaves and still holds C3LF99. `cu_atpase_p1b` has no target in this variant either. The `pca1_cd_atpase` target is unchanged (153 leaves). So the missing copper target is not caused by the five P1B outgroups alone.
- Alternative the owner may prefer: no outgroup; or a different outgroup such as a P2-type ATPase that passes the alignability rule. None of the 3 P2 or P3 decoys passed it (section 2).

## 5. Tree

| Item | Value (MEASURED) |
|---|---|
| Leaves | 311 = 5 references + 6 outgroups + 300 representatives |
| Alignment | mafft 7.505 `--auto`, 4,689 columns |
| Trim | clipkit 1.3.0 `gappy -g 0.9`: 1,339 columns, 51.90% gaps. The smart-gap trim (the default) of the same alignment gives 2,957 columns and 76.18% gaps (`smartgap_default_aborted/`). A first raxml-ng run on the smart-gap alignment was stopped after about 35 min (4 threads, first start not finished). **The gappy trim is a change from the melanin method. PROPOSED.** |
| Search | raxml-ng 2.0.4, LG+G4, alpha 1.4100, 2 parsimony starts, seed 1, 8 threads; log-likelihood -329,053.23; 2,000.8 s (job 32504321) |
| Bootstrap | **Standard** raxml-ng `--bootstrap`, **20 replicates only** (full search, LG+G4; not NNI, not the fast preset; 10 array tasks of 2 replicates, 1 thread each, 3,754 to 4,236 s per task, job 32505200). Support trees: `support.raxml.supportFBP`, `support.raxml.supportTBE`. |

Stability of the clade rule over the 20 bootstrap trees (MEASURED, `bootstrap/stability.tsv`; the 6 outgroups were passed as bounding leaves; the last line of the tool output, about wA, belongs to the PKS tree):

| Step | Replicate trees where the default rule gives a target | Target leaf set equals the best-tree target |
|---|---|---|
| cu_atpase_p1b | 3 of 20 (15%); the best tree has none | not applicable |
| pca1_cd_atpase | 20 of 20 | 0 of 20 |

The `pca1_cd_atpase` target exists in every replicate (the Pca1 reference is a single leaf on one side of a split), but its leaf set is not the same in any replicate. The half-tree split is not stable.

## 6. Targets and placement per step

Placement: `hmmbuild --symfrac 0`, `hmmalign` in 8 parts, epa-ng 0.3.8 with `--filter-acc-lwr 0.999 --filter-max 10000`, `upo_place assign --min-lwr 0.5 --max-pendant 1.0`, `assign_steps --min-support 0.5`. Job 32504483: 25 min 21 s, 8 CPUs, max RSS 2.46 GB.

| Step | References isolated | Smallest side with the references | Target leaves | Composition |
|---|---|---|---|---|
| cu_atpase_p1b | **no** | 158 | none | the side holds the 6 outgroups |
| pca1_cd_atpase | yes | 1 | 153 | 1 reference, 152 representatives. The other side has 152 leaves (4 copper references, 148 representatives). The 6 outgroups lie outside both (153 + 152 + 6 = 311). |

Counts (MEASURED, `joint_report/calls_per_step.tsv`; denominator: proteins with a row of the step; genomes of 23,376):

| Step | Proteins with a row | Target | Other side | Unassigned | Not placed | Genomes with a hit | Genomes with an assigned protein |
|---|---|---|---|---|---|---|---|
| pca1_cd_atpase | 21,516 | 20,423 (94.9%) | 1,063 | 4 | 26 | 13,959 (59.7%) | 13,219 (56.5%) |
| cu_atpase_p1b | 46,534 | no clade | | | 49 | 22,875 (97.9%, step 4) | not assigned |

Where the copper-ATPase hits lie against the `pca1_cd_atpase` target (MEASURED, from `assign.pca1_cd_atpase.tsv`): of the 45,428 proteins that hit only the copper HMM, 45,321 (99.8%) are on the other side, 56 in the Pca1 target, 14 unassigned and 37 not placed. Of the 1,106 proteins that hit both HMMs: 1,041 are on the other side, 53 in the Pca1 target, 12 not placed.

Hit pattern (`joint_report/hit_pattern_vs_target.tsv`): 20,370 proteins that hit only the `pca1_cd_atpase` HMM are in the Pca1 target; 56 proteins that hit only the copper HMM are in it; 53 that hit both are in it.

Genomes by class for `pca1_cd_atpase` (denominator: genomes of the class; classes with at least 400 genomes): Sordariomycetes 5,416 of 5,981 with a hit (5,404 assigned); Eurotiomycetes 2,207 of 3,201; Dothideomycetes 2,433 of 2,724; Saccharomycetes 1,784 of 2,560 (1,468 assigned); Pichiomycetes 36 of 2,929 (23 assigned); Agaricomycetes 526 of 1,844; Tremellomycetes 94 of 556; Lecanoromycetes 383 of 478; Leotiomycetes 286 of 429.

Reading: the HMM hits are already split by step in most proteins (65,838 of 66,944 hit one HMM). The tree shows that 99.8% of the proteins that hit only the copper HMM are not on the Pca1 side. It does not show a copper-specific region.

## 7. Timing and sizes (MEASURED)

| Stage | Time | Resources |
|---|---|---|
| Extraction, 66,944 rows, 22,926 genomes | 829 s | 4 workers, in session |
| Cluster, mafft, clipkit (job 32503817, smart-gap, stopped) | about 35 min of raxml-ng, stopped | 4 CPUs |
| Re-trim and tree (job 32504321) | raxml-ng 2,000.8 s | 8 CPUs |
| Placement (job 32504483) | 25 min 21 s | 8 CPUs, max RSS 2.46 GB |

## 8. Negative and unexpected results

- No target for `cu_atpase_p1b`, with all six outgroups or with KdpB alone.
- Half-tree target for `pca1_cd_atpase`.
- The smart-gap trim kept 76.18% gaps.
- Pichiomycetes: 36 of 2,929 genomes have a `pca1_cd_atpase` hit. Whether Pca1-type ATPases are absent from this class or the HMM misses them is not tested.

## 9. Not done here

- A tree with a P2-type outgroup that passes the screen; none was available.
- Subtype separation inside the copper block (Cu, Cd, Zn, Pb P1B subtypes).
- More than 20 bootstrap replicates.

## 10. Open decisions for the owner

1. Outgroup rule (section 4).
2. Whether `cu_atpase_p1b` keeps the label "family present" (HMM hit) given that no target can be made, and whether more references from other fungal groups should be added to the step.
3. Trim: `gappy -g 0.9` (section 5) or smart-gap with a smaller set.

## Update after the owner decisions of 2026-11-27 (PROVISIONAL)

- **Outgroups dropped (decision 1).** The outgroup leaves stay in this tree as unlabelled leaves; the clade rule and the assignment were re-run (no new tree). Targets, counts and stability without outgroups: `2026-11-27-ros-metal-placement-no-outgroup.md`. The sections above describe the run with outgroups and are kept as a record. Rooting: none (unrooted).
- **Deviations from the melanin method (decision 2), kept:** `clipkit gappy -g 0.9` instead of smart-gap (SOD, NOX, P1B; the NRPS tree used smart-gap) and, for the NOX tree, a step-stratified draw of representatives instead of a phylum-only draw.
- **Labels (decision 3):** `results/step5/ros_metal/step_labels.tsv`. `ferric_reductase`, `cu_atpase_p1b` and `nrps_ferrichrome_type` are "family present".
- **Bootstrap (decision 6):** the 20 standard replicates above are kept as a record. NNI bootstrap (`--opt-topology nni`) is used for new trees (the multicopper oxidase tree). No new tree was built for this tree, so no NNI run was made here.
