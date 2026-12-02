---
title: "Census step 5, joint tree 4: NRPS adenylation domain (siderophore NRPS, three steps)"
subtitle: "nrps_ferrichrome_type, nrps_fusarinine_type, nrps_coprinoferrin_type on one A-domain tree. PROVISIONAL."
date: 2026-11-27
---

::: {.callout-important}
## Status and limits

- All results are PROVISIONAL (`verified: false`). Labels: MEASURED = read from a file or log named here; REPORTED = from an earlier note; PROPOSED = a choice made here; UNVERIFIED = not checked.
- **`nrps_ferrichrome_type` has no target on this tree.** Its 8 references do not form a region free of other labelled leaves. The smallest side that holds them has 105 leaves and also holds the 2 coprinoferrin references and the rice 4CL outgroup. This is a result. The label for this step stays "family present" (HMM hit), not a tree region.
- The tree has 215 leaves and 66.73% gaps (smart-gap trim). Only 20 standard bootstrap replicates were run (section 5).
- UNVERIFIED: that the A domain cut from a candidate is the same module as the first A domain used for the 14 references. The candidates are cut at the best HMM domain. The references use the first A domain that passes GA (REPORTED, `results/nrps_cut/RUN.md`). Most siderophore NRPS have several A domains.
- Target = tree region bounded by labelled leaves, not an ortholog set. No product or function is claimed.
- The root is the MRCA of 3 outgroups; the rule is PROPOSED (section 4).
:::

Record: `analysis/pathway_census/results/step5/ros_metal/nrps_joint/`. Code: as in the note of joint tree 1 (`2026-11-27-ros-metal-placement-sod-fold.md`, section 9).

## 1. Steps and candidate set

| Step | HMM length | min_score | Rows (MEASURED) |
|---|---|---|---|
| nrps_ferrichrome_type | 407 | 282.9 | 24,645 |
| nrps_fusarinine_type | 383 | 546.8 | 8,845 |
| nrps_coprinoferrin_type | 407 | 497.1 | 687 |

- Union 34,177 proteins; no protein has a row in two of these steps (MEASURED, `union_summary.json`). Domains cut: 34,161 (16 failures). Cut length 9 to 496, median 423.

## 2. Leaves (MEASURED)

- References (14, A-domain cuts from `refs/siderophore_iron/*.faa`, 371 to 435 residues): ferrichrome type Q4WR82 (sidC), O43103 (Sid2), Q9P7T1 (Sib1), I1RN14 (NPS2 G. zeae), Q5D6D7 (NPS2 C. heterostrophus), Q4PEM9 (Fer3), Q52US9 (Fso1), K7NCX6 (sidN); fusarinine type Q4WF53 (sidD), Q5D6D3 (NPS6 C. heterostrophus), I1RIV2 (NPS6 G. zeae), Q09MP4 (NPS6 A. brassicicola); coprinoferrin type A8NF97 (Cpf1), A0A248AFK6 (NPS2 C. subvermispora).
- Decoys (6 of 6 pass the screen; cut to the A domain of the HMM where they score highest): Q4WF61 (sidE), P27742 (ACV synthetase), P07702 (Lys2), Q01886 (HC-toxin synthetase), Q4WMJ7 (gliP), Q00869 (enniatin synthase). Scores 88.4 to 362.4 on the step HMMs (`inputs_nrps/decoys_decision.tsv`).
- Named leaves (10): reviewed fungal AMP-binding family members (Pfam PF00501; 360 fungal and 400 non-fungal entries fetched on 2026-11-27) that pass the screen on the `nrps_ferrichrome_type` HMM and score below the floors of all three HMMs, one per organism: Q4WVN4 (pes3), S3DQP3 (gloA), A0A0S6XHH0 (frbI), I1RF49 (NRPS4 G. zeae), Q5AUZ6 (atnA), A0A179H164 (lcsA), K0E4D7 (ecdA), G3J456 (cm3A), S0DLP2 (apf1), A0A144KPJ6 (TES). Scores 246.5 to 255.7, floor 282.9. The text of each record is in `inputs_nrps/leaves/provenance.tsv`; the product names there are UniProt text, not claims.
- Outgroups (3, non-fungal only): P09095 (tycA, Brevibacillus parabrevis, a bacterial NRPS; score 257.3), P17814 (rice 4CL1, a plant CoA ligase; 94.3), Q6D107 (Pectobacterium Aas; 41.9). 3 fungal outgroups were dropped by the non-fungal rule.

## 3. Clustering and sampling check

- mmseqs2 17-b804f `--min-seq-id I -c 0.8 --cov-mode 0` on 34,161 domains: identity 0.3 gives 60 clusters, 0.5 gives 182, 0.7 gives 1,118 (MEASURED). Rule of the melanin run: lowest identity with at least 100 clusters = 0.5; 182 is under the cap of 300, so all 182 are representatives and no draw was made.
- Every cluster has its representative in the tree: all 34,161 domains (100%) lie in a cluster whose representative is a leaf (`joint_report/sampling_check.tsv`). This is true by construction at 0.5 identity and 0.8 coverage; it does not say the 182 reps are dense: 157 clusters hold 24,638 ferrichrome-type domains.
- Representatives by phylum (clusters): Ascomycota 121, Basidiomycota 34, Chytridiomycota 15, Basidiobolomycota 7, Entomophthoromycota 3, Blastocladiomycota 2.

| Representative's best step | Clusters | Domains | Clusters with more than one best step |
|---|---|---|---|
| nrps_ferrichrome_type | 157 | 24,638 | 0 |
| nrps_fusarinine_type | 17 | 8,838 | 0 |
| nrps_coprinoferrin_type | 8 | 685 | 0 |

## 4. Outgroup rule (PROPOSED, owner decision needed)

Same rule as the SOD tree: non-fungal reviewed family members that pass the alignability screen and score below all floors; root at their MRCA for display. The target rule does not use the root. Here the outgroups are a bacterial NRPS (tycA), a plant CoA ligase (4CL1) and a bacterial AMP-binding protein (Aas). They are far relatives of the A domain; tycA scores 257.3 on the ferrichrome HMM (floor 282.9). The root position is not tested.

## 5. Tree

| Item | Value (MEASURED) |
|---|---|
| Leaves | 215 = 14 references + 6 decoys + 10 named + 3 outgroups + 182 representatives |
| Alignment | mafft 7.505 `--auto`, 1,722 columns; clipkit 1.3.0 smart-gap (the default): 1,121 columns, 66.73% gaps |
| Search | raxml-ng 2.0.4, LG+G4, alpha 1.3465, 2 parsimony starts, seed 1, 3 threads; log-likelihood -151,319.14; 3,032 s |
| Bootstrap | **Standard** raxml-ng `--bootstrap` (full search, LG+G4; not NNI, not the fast preset), **20 replicates only** (10 array tasks of 2, 1 thread each, 1,794 to 2,216 s per task; job 32505199). Support trees: `support.raxml.supportFBP`, `support.raxml.supportTBE`. |

Stability of the clade rule over the 20 bootstrap trees (MEASURED, `bootstrap/stability.tsv`; the 10 named leaves and the 3 outgroups were passed as bounding leaves; the last line of the tool output, about wA, belongs to the PKS tree):

| Step | Replicate trees where the default rule gives a target | Target leaf set equals the best-tree target |
|---|---|---|
| nrps_ferrichrome_type | 5 of 20 (25%); the best tree has none | not applicable |
| nrps_fusarinine_type | 20 of 20 | 17 of 20 |
| nrps_coprinoferrin_type | 20 of 20 | 0 of 20 (median Jaccard index with the best-tree target 0.44) |

The coprinoferrin target exists in every replicate but its leaf set changes (the representatives that lie next to the references differ). The fusarinine target is stable. The ferrichrome result (no target) is the usual result in 15 of 20 replicates; in 5 replicates a target exists.

## 6. Targets and placement

| Step | References isolated | Smallest side with references | Target leaves | Target composition |
|---|---|---|---|---|
| nrps_ferrichrome_type | **no** | 105 | none | the side holds the 2 coprinoferrin references, rice 4CL and other labelled leaves |
| nrps_fusarinine_type | yes | 7 | 7 | 4 references, 3 representatives |
| nrps_coprinoferrin_type | yes | 2 | 8 | 2 references, 6 representatives |

The two targets share 0 leaves. Placement: epa-ng 0.3.8 with `--filter-acc-lwr 0.999 --filter-max 10000`, `upo_place assign --min-lwr 0.5 --max-pendant 1.0`.

Counts (MEASURED, `joint_report/calls_per_step.tsv`; denominator: proteins with a row of the step; genomes of 23,376):

| Step | Proteins with a row | Target | Other side | Unassigned | Not placed | Genomes with a hit | Genomes with an assigned protein |
|---|---|---|---|---|---|---|---|
| nrps_fusarinine_type | 8,845 | 8,815 (99.7%) | 15 | 8 | 7 | 8,068 (34.5%) | 8,039 (34.4%) |
| nrps_coprinoferrin_type | 687 | 677 (98.5%) | 8 | 0 | 2 | 674 (2.9%) | 664 (2.8%) |
| nrps_ferrichrome_type | 24,645 | no clade | | | 7 | 13,388 (57.3%, step 4) | not assigned |

Where the ferrichrome-type hits lie (24,645 proteins; MEASURED from `assign.*.tsv`): 23,762 are on the other side of both existing targets, 875 (3.6%) are inside the coprinoferrin target, 1 is unassigned, 7 were not placed. So 875 proteins that hit the ferrichrome HMM at its floor sit in the region of the two coprinoferrin references (Agaricomycetes proteins; the class table below). For the other 23,762 the tree gives no step label. They are on the other side of the fusarinine and coprinoferrin targets, next to decoys, named leaves, outgroups or ferrichrome references.

Genomes by class (`joint_report/genomes_by_class.tsv`; denominator: genomes of the class; classes with at least 300 genomes): coprinoferrin hits only in Agaricomycetes (674 of 1,844 genomes, 36.6%) and none in the 10 other listed classes. Fusarinine hits: Eurotiomycetes 2,493 of 3,201 (77.9%), Sordariomycetes 3,685 of 5,981 (61.6%), Dothideomycetes 1,678 of 2,724 (61.6%), Leotiomycetes 205 of 429 (47.8%); none in Pichiomycetes, Saccharomycetes, Agaricomycetes, Tremellomycetes, Lecanoromycetes (0 of 478), Dipodascomycetes, Microbotryomycetes.

## 7. Timing and sizes (MEASURED)

| Stage | Time | Resources |
|---|---|---|
| Extraction, 34,177 rows, 14,134 genomes | 538 s | 4 workers, in session |
| Prepare (cluster, mafft, clipkit, raxml-ng, clades) | 51 min 37 s (09:50:13 to 10:41:50); raxml-ng 3,032 s | 3 CPUs, in session (new SLURM jobs were blocked: `AssocGrpMemLimit`) |
| Placement | 5 min 7 s (job 32504300, COMPLETED) | 8 CPUs, max RSS 1.1 GB, parallel hmmalign |

## 8. Negative and unexpected results

- No target for `nrps_ferrichrome_type`.
- Gaps of 66.73% in the trimmed alignment.
- All 674 genomes with a coprinoferrin-type hit are Agaricomycetes; the 21,532 genomes of all other classes have none (MEASURED). The step is narrow by hit, as in step 4 (REPORTED).

## 9. Not done here

- More than 20 bootstrap replicates; a second tree; the unchecked-leaf placement (the ROS candidate-leaf table has no NRPS rows).
- A variant target for the ferrichrome step (for example the 105-leaf side). Not computed.
- A check that the candidate domain is the same A-domain position as the reference cut.
- Per-module analysis of multi-A-domain proteins.

## 10. Open decisions for the owner

1. Outgroup rule (section 4).
2. Whether "family present" (HMM hit) is the label for `nrps_ferrichrome_type`, or a variant target is defined.
3. Whether the 875 ferrichrome-HMM hits in the coprinoferrin region count for either step.

## Update after the owner decisions of 2026-11-27 (PROVISIONAL)

- **Outgroups dropped (decision 1).** The outgroup leaves stay in this tree as unlabelled leaves; the clade rule and the assignment were re-run (no new tree). Targets, counts and stability without outgroups: `2026-11-27-ros-metal-placement-no-outgroup.md`. The sections above describe the run with outgroups and are kept as a record. Rooting: none (unrooted).
- **Deviations from the melanin method (decision 2), kept:** `clipkit gappy -g 0.9` instead of smart-gap (SOD, NOX, P1B; the NRPS tree used smart-gap) and, for the NOX tree, a step-stratified draw of representatives instead of a phylum-only draw.
- **Labels (decision 3):** `results/step5/ros_metal/step_labels.tsv`. `ferric_reductase`, `cu_atpase_p1b` and `nrps_ferrichrome_type` are "family present".
- **Bootstrap (decision 6):** the 20 standard replicates above are kept as a record. NNI bootstrap (`--opt-topology nni`) is used for new trees (the multicopper oxidase tree). No new tree was built for this tree, so no NNI run was made here.
