---
title: "Census step 5, joint tree 2: NADPH oxidase and ferric reductase (nox_a, nox_b, ferric_reductase)"
subtitle: "ROS NOX steps and the metal ferric reductase step on one tree. PROVISIONAL."
date: 2026-11-27
---

::: {.callout-important}
## Status and limits

- All results are PROVISIONAL (`verified: false`). Labels: MEASURED = read from a file or log named here; REPORTED = from an earlier note; PROPOSED = a choice made here; UNVERIFIED = not checked.
- **Sampling is thin for `ferric_reductase`.** 248,134 domains form 5,563 clusters at 0.5 identity. 5,516 clusters have a ferric-reductase best row. 253 of them are in the tree. These 253 clusters hold 7,192 of the 238,621 domains of that kind (3.0%). 6.1% of the placements (15,385 of 250,555) have a pendant length above 1.0 (MEASURED).
- **The `ferric_reductase` target is 290 of 330 leaves.** A "target" call for this step means "in the large block of the tree that holds the 7 ferric-reductase references". It does not separate Fre-type subfamilies.
- **The representatives were drawn per step, not per phylum alone** (section 3). This is a change from the melanin rule (PROPOSED). Without it, about 3 NOX clusters would have been drawn of 47.
- All three steps have a target on this tree. The `nox_a` target has 7 leaves and the `nox_b` target 6 leaves, one of which is the human NOX2 decoy P04839.
- Trim: `gappy -g 0.9`, not the smart-gap default (section 5). PROPOSED.
- **Stability is low for the `ferric_reductase` target:** the default rule gives a target in 4 of 20 bootstrap trees (section 5). Only 20 standard replicates were run.
- Target = tree region, not an ortholog set. No protein is shown to be a NADPH oxidase or a ferric reductase.
:::

Record: `analysis/pathway_census/results/step5/ros_metal/nox_joint/`. Code as in the note of joint tree 1 (`2026-11-27-ros-metal-placement-sod-fold.md`, section 9).

## 1. Steps and candidate set

| Step | Pathway | HMM length | min_score | Rows (MEASURED) |
|---|---|---|---|---|
| nox_a | antioxidant_ros | 553 | 1,035.7 | 12,302 |
| nox_b | antioxidant_ros | 572 | 1,022.1 | 8,904 |
| ferric_reductase | siderophore_iron | 689 | 118.9 | 229,497 |

- Union 248,282 proteins: 245,861 hit one step, 2,421 hit two (`union_summary.json`). The 2,421 are the ferric_reductase and nox_b pair of the step 4 note (REPORTED). The cut domain of each protein comes from the HMM with the higher raw score (PROPOSED, as in the PKS tree). By the best row of the cluster representative, the clusters hold 238,621 domains (`ferric_reductase`), 9,488 (`nox_b`) and 25 (`nox_a`) (`joint_report/sampling_check.tsv`); the `nox_a` HMM scores lower than the `nox_b` HMM on most proteins, so the cut of most `nox_a` hits comes from another HMM.
- Domains: 248,134 of 248,282 cut (148 failures). Cut length: first quartile 465, median 550, 95th percentile 719, maximum 907 (MEASURED from `domains.faa`; a few cuts are very short).

## 2. Leaves (MEASURED)

- References (14): ferric_reductase P32791 (Fre1), P36033 (Fre2), Q08905 (Fre3), Q04800 (Frp1 of S. pombe), Q4WR75 (FreB of A. fumigatus), Q5A446 (Fre1 of C. albicans), G2X8Y4 (FreB of V. dahliae); nox_a G2X9I0 (NoxA of V. dahliae), Q8J0N4 (noxA of A. nidulans), B0BES1 (NoxA of B. cinerea), Q7RW00 (Nox1 of N. crassa); nox_b G2XIE8 (NoxB of V. dahliae), V5IKM9 (Nox2 of N. crassa), F8WSD7 (NoxB of A. alternata).
- Decoys (2 of 3 pass the screen; per-step scope: both are decoys of `ferric_reductase` only): P04839 (human CYBB, NOX2; best on the `nox_b` HMM, 307.0 bits, coverage 0.722) and Q9FIJ0 (Arabidopsis RBOHD; `nox_b` HMM, 245.0 bits). P53109 (AIM14 of S. cerevisiae) fails the screen on all three HMMs (97.6 bits on the `ferric_reductase` HMM, coverage 0.479, under 0.5).
- Named leaves (10): AIM14 homologs of the Saccharomycotina (Pfam PF01794, PF08022, PF08030; 104 fungal and 279 non-fungal rows fetched on 2026-11-27, 210 distinct accessions): C4Y9R6, C5E4F2, A3LN69, Q6BM09, A7TQE6, C8Z891, C5E398, A5DE11, Q6CIY2, C5M5S1. Scores 76.5 to 105.4 on the `ferric_reductase` HMM (floor 118.9). All 10 are yeasts of one subphylum; the rule takes the best scores, one per organism.
- Outgroups (4, non-fungal only): Q9LMM2 (Arabidopsis FRO1), Q8HZK2 (pig DUOX2), Q9VQH2 (Drosophila Duox), Q2HXK9 (potato RBOHD). Scores 103.9 to 114.4 on the `ferric_reductase` HMM. Two fungal outgroups (Q75CQ8 FRE8, B9WB34 AIM14) were dropped by the non-fungal rule.

## 3. Clustering and sampling check

- mmseqs2 17-b804f, `-c 0.8 --cov-mode 0`, 248,134 domains: identity 0.5 gives 5,563 clusters, 0.7 gives 16,204 (MEASURED; 2 threads). Clusters by best step: ferric_reductase 5,516, nox_a 25, nox_b 22; 3 clusters have more than one best step.
- Rule used (PROPOSED; `curation_scripts/ros_metal_placement/stratified_reps.py`): the cap of 300 is shared over the steps by water-filling (a step with fewer clusters than its share takes all). Result: nox_b 22 of 22, nox_a 25 of 25, ferric_reductase 253 of 5,516, drawn by phylum within the step (seed 1).

| Representative's best step | Clusters | Drawn | Domains in these clusters | Domains in clusters of the drawn representatives |
|---|---|---|---|---|
| ferric_reductase | 5,516 | 253 | 238,621 | 7,192 (3.0%) |
| nox_a | 25 | 25 | 25 | 25 |
| nox_b | 22 | 22 | 9,488 | 9,488 |

- In total 16,705 of 248,134 domains (6.7%) are in a cluster whose representative is a leaf. Nearest labelled leaf of each of the 300 representatives: median patristic distance 2.78, quartiles 2.17 and 3.39, maximum 6.33 (MEASURED).
- Clusters by phylum (all 5,563): Ascomycota 4,268, Basidiomycota 1,113, Mucoromycota 69, Chytridiomycota 56, Kickxellomycota 23, Mortierellomycota 9, and 8 phyla with 1 to 6 clusters (`stratified_reps_by_phylum.tsv`; the column `n_selected` of that file counts all clusters, because the report is made on all clusters; the drawn set is `rep_ids.txt`).

## 4. Outgroup rule (PROPOSED, owner decision needed)

Same rule as the SOD tree: non-fungal reviewed family members that pass the alignability screen and score below all floors; root at their MRCA for display. The target rule does not use the root. The outgroups are NOX-family and ferric-reductase-family proteins of animals and plants (DUOX, RBOH, FRO), so they are related to the references and fall in the NOX region. The root position is not tested. The alternative is no outgroup.

## 5. Tree

| Item | Value (MEASURED) |
|---|---|
| Leaves | 330 = 14 references + 2 decoys + 10 named + 4 outgroups + 300 representatives |
| Alignment | mafft 7.505 `--auto`, 3,407 columns |
| Trim | clipkit 1.3.0 `gappy -g 0.9`: 972 columns, 59.31% gaps. The smart-gap trim (the default) of the same alignment gives 2,679 columns and 83.28% gaps. A first raxml-ng run on it was stopped after about 5 min. **The gappy trim is a change from the melanin method. PROPOSED.** |
| Search | raxml-ng 2.0.4, LG+G4, alpha 1.8365, 2 parsimony starts, seed 1, 4 threads (in session); log-likelihood -264,864.09; 3,263.8 s |
| Bootstrap | **Standard** raxml-ng `--bootstrap`, **20 replicates only** (full search, LG+G4; not NNI, not the fast preset; 10 array tasks of 2 replicates, 1 thread each, 2,608 to 3,775 s per task, job 32505201). Support trees: `support.raxml.supportFBP`, `support.raxml.supportTBE`. |

Stability of the clade rule over the 20 bootstrap trees (MEASURED, `bootstrap/stability.tsv`; the 10 named leaves and the 4 outgroups were passed as bounding leaves; the decoys per step; the last line of the tool output, about wA, belongs to the PKS tree):

| Step | Replicate trees where the default rule gives a target | Target leaf set equals the best-tree target |
|---|---|---|
| nox_a | 20 of 20 | 12 of 20 |
| nox_b | 20 of 20 | 4 of 20 |
| ferric_reductase | **4 of 20 (20%)** | 0 of 20 |

In 16 of 20 replicates the 7 ferric-reductase references are not a region free of the labelled non-target leaves (decoys, named AIM14 leaves, outgroups, NOX references). So the 290-leaf target of the best tree is not a stable result. The NOX targets exist in all replicates, but their leaf sets (which representatives lie next to the references) change.

## 6. Targets and placement per step

Placement: `hmmbuild --symfrac 0`, `hmmalign` in 8 parts, epa-ng 0.3.8 with `--filter-acc-lwr 0.999 --filter-max 10000`, `upo_place assign --min-lwr 0.5 --max-pendant 1.0`, `assign_steps --min-support 0.5`. Job 32504827: 36 min 31 s, 8 CPUs, max RSS 8.26 GB.

| Step | References isolated | Smallest side with the references | Target leaves | Composition |
|---|---|---|---|---|
| nox_a | yes | 4 | 7 | 4 references, 3 representatives |
| nox_b | yes | 4 | 6 | 3 references, 2 representatives, 1 decoy (P04839, human CYBB) |
| ferric_reductase | yes | 270 | 290 | 7 references, 283 representatives |

The targets share 0 leaves. Proteins that are `target` for more than one step: 0 of 248,134.

Counts (MEASURED, `joint_report/calls_per_step.tsv`; denominator: proteins with a row of the step; genomes of 23,376):

| Step | Proteins with a row | Target | Other side | Unassigned | Not placed | Genomes with a hit | Genomes with an assigned protein |
|---|---|---|---|---|---|---|---|
| nox_a | 12,302 | 12,276 (99.8%) | 25 | 0 | 1 | 11,919 (51.0%) | 11,893 (50.9%) |
| nox_b | 8,904 | 8,879 (99.7%) | 22 | 0 | 3 | 8,848 (37.9%) | 8,823 (37.7%) |
| ferric_reductase | 229,497 | 208,800 (91.0%) | 20,348 | 205 | 144 | 23,034 (98.5%) | 22,710 (97.2%) |

Hit pattern against the targets (`joint_report/hit_pattern_vs_target.tsv`; denominator: 248,134 placed proteins plus 148 not placed):

- All 2,421 proteins that hit both `ferric_reductase` and `nox_b` lie in the `nox_b` target (2,421 of 2,421).
- 3,426 proteins that hit only `ferric_reductase` lie in the `nox_b` target and 590 in the `nox_a` target. So 6,437 of 229,497 `ferric_reductase` hits (2.8%) sit in a NOX target (2,421 + 3,426 + 590).
- 208,800 `ferric_reductase` hits lie in the `ferric_reductase` target; 14,260 lie in no target.
- 25 `nox_a` hits and 22 `nox_b` hits lie in the `ferric_reductase` target.

How to read this: the NOX HMMs hit NOX proteins and the tree puts them in the 6-leaf and 7-leaf regions, around the NOX references and the human NOX2 decoy. The ferric-reductase HMM has a hit in 98.5% of genomes; 2.8% of its hits are NOX-type by placement. Without the tree, the `ferric_reductase` row count would include these proteins.

Genomes by class (`joint_report/genomes_by_class.tsv`; denominator: genomes of the class): `nox_a` hits: Sordariomycetes 5,758 of 5,981; Eurotiomycetes 3,035 of 3,201; Dothideomycetes 2,314 of 2,724; Leotiomycetes 383 of 429; Lecanoromycetes 375 of 478; Pichiomycetes 2 of 2,929; Saccharomycetes 0 of 2,560; Agaricomycetes 1 of 1,844; Tremellomycetes 0 of 556. `nox_b` hits: Sordariomycetes 5,742; Eurotiomycetes 383 of 3,201 (12.0%); Dothideomycetes 1,938 of 2,724; Leotiomycetes 411 of 429; Lecanoromycetes 149 of 478; Pichiomycetes 1; Saccharomycetes 0; Agaricomycetes 1; Tremellomycetes 0. `ferric_reductase` hits are in 94.9% (Agaricomycetes) to 100% (Pichiomycetes, Tremellomycetes, Lecanoromycetes, Leotiomycetes) of the genomes of each class listed, and in 98.5% of all 23,376.

## 7. The unchecked ROS candidate leaves of NOX (`refs/antioxidant_ros/candidate_tree_leaves.tsv`)

Three picks, fetched from UniProt on 2026-11-27 (lengths equal the table: 3 of 3), were placed on the finished tree without becoming leaves (`nox_joint/extra_picks/`).

| Accession | Phylum | Best HMM (score) | Floor of that HMM | Call |
|---|---|---|---|---|
| A0A060S2I1 (Pycnoporus cinnabarinus) | Basidiomycota | nox_b (795.2) | 1,022.1 | `nox_b` target (LWR 1.00, pendant 0.375); other side for `nox_a` and `ferric_reductase` |
| A0A0B7MUQ4 (Parasitella parasitica) | Mucoromycota | ferric_reductase (141.7) | 118.9 | `ferric_reductase` target (LWR 1.00, pendant 1.66) |
| A0A4P9X7L8 (Caulochytrium protostelioides) | Chytridiomycota | ferric_reductase (230.2) | 118.9 | `ferric_reductase` target (LWR 1.00, pendant 1.36) |

- **I could not verify any of the 3.** The picks were made for both `nox_a` and `nox_b` by a Pfam and length rule. The Mucoromycota and Chytridiomycota picks score best on the ferric_reductase HMM, above its floor, and fall in its region. They are not in a NOX region. The ROS candidate-set note already says they may be ferric reductases (REPORTED). The two pendant lengths are above 1.0. The Basidiomycota pick falls in the `nox_b` region with a short pendant; its score is below the `nox_b` floor.
- None of the picks was used as a boundary leaf. UNVERIFIED: their subfamily.

## 8. Timing and sizes (MEASURED)

| Stage | Time | Resources |
|---|---|---|
| Extraction, 248,282 rows, 23,034 genomes | 1,388 s | 4 workers, in session |
| mmseqs2 at 0.5 and 0.7 | several minutes | 2 threads |
| Prepare (mafft, clipkit smart-gap stopped) | about 5 min before the stop | 4 CPUs |
| Re-trim and tree | raxml-ng 3,263.8 s | 4 threads, in session |
| Placement (job 32504827) | 36 min 31 s | 8 CPUs, max RSS 8.26 GB, 248,134 queries |

## 9. Negative and unexpected results

- The `ferric_reductase` target is 290 of 330 leaves.
- Sampling covers 3.0% of the ferric-reductase-best domains with a representative.
- 2.8% of the `ferric_reductase` hits are in a NOX target.
- NOX hits are almost absent in yeasts: `nox_a` hits in 0 of 2,560 Saccharomycetes genomes and 2 of 2,929 Pichiomycetes. This agrees with step 4 (REPORTED: nox_a in 51.0% of genomes) and with the tree labels; the cause is not tested.

## 10. Not done here

- More than 20 bootstrap replicates; a larger cap for `ferric_reductase` (for example 1,000 representatives); subfamily separation inside the 290-leaf block (Fre, Frp, Aim14).
- A second tree with other named leaves.
- A check of the 14,260 `ferric_reductase` hits that lie in no target.

## 11. Open decisions for the owner

1. Outgroup rule (section 4).
2. Trim and sampling: gappy 0.9 and the step-stratified draw (sections 3 and 5), or the melanin defaults.
3. Whether the label of `ferric_reductase` is "family present" (a 290-leaf block) and whether the 6,437 NOX-type hits are removed from its count.

## Update after the owner decisions of 2026-11-27 (PROVISIONAL)

- **Outgroups dropped (decision 1).** The outgroup leaves stay in this tree as unlabelled leaves; the clade rule and the assignment were re-run (no new tree). Targets, counts and stability without outgroups: `2026-11-27-ros-metal-placement-no-outgroup.md`. The sections above describe the run with outgroups and are kept as a record. Rooting: none (unrooted).
- **Deviations from the melanin method (decision 2), kept:** `clipkit gappy -g 0.9` instead of smart-gap (SOD, NOX, P1B; the NRPS tree used smart-gap) and, for the NOX tree, a step-stratified draw of representatives instead of a phylum-only draw.
- **Labels (decision 3):** `results/step5/ros_metal/step_labels.tsv`. `ferric_reductase`, `cu_atpase_p1b` and `nrps_ferrichrome_type` are "family present".
- **Bootstrap (decision 6):** the 20 standard replicates above are kept as a record. NNI bootstrap (`--opt-topology nni`) is used for new trees (the multicopper oxidase tree). No new tree was built for this tree, so no NNI run was made here.
