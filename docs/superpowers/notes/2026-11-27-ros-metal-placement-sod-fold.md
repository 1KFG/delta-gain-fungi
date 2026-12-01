---
title: "Census step 5, joint tree 1: Cu/Zn SOD fold (sod_cuzn, sod_cu_only, ccs1)"
subtitle: "Pilot of the ROS and metal joint-tree placement run. PROVISIONAL."
date: 2026-11-27
---

::: {.callout-important}
## Status and limits

- All results are PROVISIONAL. Every pathway file has `verified: false`. Labels: MEASURED = read from a file or log named here; REPORTED = taken from an earlier note; PROPOSED = a choice made here; UNVERIFIED = not checked.
- The rows are HMM hits at the step 4 `min_scores`. A "target" is a tree region bounded by the labelled leaves of this tree (15 references, 1 named leaf, 6 outgroups, no decoy). It is not an ortholog set and not a function call.
- **The three families are not connected by this alignment.** Patristic distance between references of two families is 4.17 to 5.85 substitutions per site (MEASURED, `joint_report/labelled_distances.tsv`). The tree separates the families by alignment blocks, not by shared history. A region call on this tree tells which family block a protein sits in. It does not tell how the families are related.
- **Sampling is thin for `sod_cuzn`.** At 0.5 identity the 19,839 `sod_cuzn` domains form 25 clusters. The cap of 300 drew 7 of them. The `sod_cuzn` target has 7 leaves (6 references, 1 representative).
- **Only 20 standard bootstrap replicates were run.** The `sod_cuzn` target exists in 9 of 20 replicate trees (section 5).
- The root is the MRCA of 6 outgroups. This rule is PROPOSED and needs an owner decision (section 4). The target rule does not use the root.
- The unchecked ROS candidate leaves were NOT used as tree leaves. They were placed on the finished tree (section 7).
:::

Record: `analysis/pathway_census/results/step5/ros_metal/sod_joint/` (git-ignored; small tables force-added). Code: `curation_scripts/ros_metal_placement/`, `slurm/step5_*_joint.sbatch`, `bin/step5_joint.py` (from the melanin branch; three small patches, section 9).

## 1. Steps on this tree and the candidate set

| Step | Pathway | HMM length | min_score | Rows (MEASURED, `results/search/sod_joint/`) |
|---|---|---|---|---|
| sod_cuzn | antioxidant_ros | 154 | 242.7 | 19,846 |
| sod_cu_only | antioxidant_ros | 253 | 66.9 | 24,216 |
| ccs1 | copper | 237 | 84.5 | 19,984 |

- Union: 64,046 proteins. **No protein has a row in two of these steps** (64,046 proteins with 1 step; 0 with 2). The step 4 note listed no pair among these three steps either (REPORTED).
- The ROS candidate-set note lists `atx1` among the sets to merge. I did not put `atx1` on this tree. ATX1 is a small metal-binding chaperone, not a SOD fold, and its decoy P38636 scores 25.4 bits on the `ccs1` HMM with coverage 0.262 (MEASURED, `inputs_sod/decoys_decision.tsv`). It fails the alignability rule.
- Domains: 64,028 of 64,046 cut (18 failures: `id_not_in_protein_file`, `bad_coordinates`). Cut length 51 to 373 residues, median 196, for the 919 sequences of the first (aborted) alignment (MEASURED).

## 2. Leaves

References (15, MEASURED, `inputs_sod/refs_all.faa`; labels from `refs/`):

| Step | Accessions |
|---|---|
| sod_cuzn (6) | P00445 (S. cerevisiae SOD1), P28758 (S. pombe), P07509 (N. crassa), Q9Y8D9 (A. fumigatus SOD1), J9VLJ9 (C. neoformans), O59924 (C. albicans SOD1) |
| sod_cu_only (4) | Q5AD07 (C. albicans SOD5), Q5AD05 (SOD4), Q5ACV9 (SOD6), D4B5D4 (T. mentagrophytes) |
| ccs1 (5) | P40202 (S. cerevisiae CCS1), Q10357 (S. pombe), Q6FU61 (C. glabrata), Q6BZU2 (Y. lipolytica), Q4X1K0 (A. fumigatus) |

- **Decoys: none in the tree.** All decoys listed for these steps are references of a sibling step (so they are leaves already and bound the other step) except P38636 (ATX1), which failed the screen. Per-step decoy files are empty.
- **Cross-scores of the references (MEASURED, `inputs_sod/screen_refs_decoys.tsv`).** The `sod_cuzn` HMM gives no hit at E 1000 for the 5 CCS references and for D4B5D4. The `ccs1` HMM gives no hit for any SOD reference. The `sod_cu_only` HMM scores the 6 Cu/Zn references 26.5 to 43.4 bits with coverage 0.32 to 0.48 (fails the 0.5 rule). The `sod_cuzn` HMM scores Q5AD07, Q5AD05, Q5ACV9 at 31.1 to 41.8 bits. The three HMMs separate the three families.
- Named leaf (1): Q12548 (A. japonicus sodC, 120 residues; best score 142.3 on the `sod_cuzn` HMM, floor 242.7). Rule: UniProt reviewed fungal family members of Pfam PF00080 (33 fungal, 162 non-fungal entries fetched on 2026-11-27), passing the alignability screen (best domain at least 10 bits, covering at least 0.5 of the `sod_cuzn` HMM), below the floor of every step HMM. 159 of 195 were eligible. The exclusion table lists 31 entries at or above the `sod_cuzn` floor and 9 reference ids (`leaves/exclusions.tsv`). Only 1 eligible fungal entry (one per organism) was left for a named leaf.
- Outgroups (6): O73872 (Danio rerio SOD1), P34697 (C. elegans sod-1), P41973 (D. willistoni Sod1), A2XGP6 (rice SODCC1), Q9RU48 (Deinococcus radiodurans sodC), Q9CBI6 (Mycobacterium leprae sodC). Same source, same screen; non-fungal only. Scores 16.6 to 225.7 on the `sod_cuzn` HMM; all below every floor.

## 3. Clustering and sampling check

- Tool: mmseqs2 17-b804f `easy-cluster --min-seq-id 0.5 -c 0.8 --cov-mode 0`. Clusters on the 64,028 domains (MEASURED): identity 0.3 gives 418, 0.4 gives 542, 0.5 gives 897, 0.7 gives 2,878, 0.8 gives 4,710, 0.9 gives 7,743.
- Rule of the melanin run (PROPOSED there, kept here): the lowest identity with at least 100 clusters (0.5), cap 300 representatives, stratified by phylum, seed 1. 897 clusters, 300 drawn.
- A first try with cap 1,000 (all 897 clusters; 919 leaves) was stopped. The smart-gap trim kept 2,131 columns with 90.63% gaps (MEASURED, `cap1000_aborted/smartgap_v1_not_run/raxml.log`), and raxml-ng ran 23 min for the first SPR round (4 threads). Stopped after about 31 min of raxml-ng (2 SPR rounds finished). Files kept in `cap1000_aborted/`.

| Representative's best step | Clusters | Drawn | Domains in these clusters | Domains in clusters of the drawn representatives | Clusters with more than one best step |
|---|---|---|---|---|---|
| ccs1 | 198 | 70 | 19,979 | 9,484 | 0 |
| sod_cu_only | 674 | 223 | 24,210 | 10,553 | 0 |
| sod_cuzn | 25 | 7 | 19,839 | 12,671 | 1 |

(MEASURED, `joint_report/sampling_check.tsv`.) 32,708 of 64,028 domains (51.1%) are in a cluster whose representative is in the tree. The others are placed next to a representative of another cluster. By phylum the 897 clusters are: Ascomycota 685, Basidiomycota 70, Kickxellomycota 33, Mucoromycota 27, Zoopagomycota 17, Chytridiomycota 16, Mortierellomycota 15, Glomeromycota 13, Blastocladiomycota 7, Entomophthoromycota 6, Aphelidiomycota 3, Calcarisporiellomycota 3, Basidiobolomycota 2 (`reps_by_phylum.tsv`). The 300 drawn representatives are in `rep_ids.txt`.
- Nearest labelled leaf of each of the 300 representatives: median patristic distance 2.04, quartiles 1.65 and 2.49, maximum 6.06 (MEASURED, `joint_report/nearest_labelled.tsv`). Most representatives are far from every labelled leaf.

## 4. Outgroup rule (PROPOSED, owner decision needed)

Rule used: outgroups are non-fungal reviewed members of the Pfam family of the fold (PF00080) that pass the alignability screen and score below all step floors; at most 6, taken at evenly spaced score ranks. The tree is rooted at their MRCA for display. The target rule (largest side with all references of the step and no labelled leaf of another kind) does not use the root.

- The 4 eukaryotic outgroups sit 0.97 to 1.29 substitutions per site from P00445. They are close to the `sod_cuzn` block. So the root is inside the neighbourhood of the Cu/Zn SOD block. It is not an outgroup of the three families. The two bacterial outgroups are 2.56 and 3.25 from P00445.
- Because the outgroups bound the targets, the `sod_cuzn` target excludes the animal, plant and bacterial SODs and the named leaf. This is the cause of the 7-leaf target.
- Alternative the owner may prefer: no outgroup (as in the PKS tree). The targets would then be bounded only by the references of the other two steps and Q12548.

## 5. Tree

| Item | Value (MEASURED) |
|---|---|
| Leaves | 322 = 15 references + 1 named + 6 outgroups + 300 representatives |
| Alignment | mafft 7.505 `--auto`, 1,362 columns |
| Trim | clipkit 1.3.0 `gappy -g 0.9`: 405 columns, 55.49% gaps. The smart-gap trim of the same alignment gives 1,187 columns and 83.10% gaps (`ref_set.smartgap.afa`). **This is a change from the melanin method (smart-gap). PROPOSED.** |
| Model, search | raxml-ng 2.0.4, LG+G4, alpha 2.4815, 2 parsimony starts (`pars{2}`), seed 1, 4 threads, adaptive search |
| Log-likelihood | -106,814.31 (best). 5 near-zero branches |
| Time | raxml-ng 1,226.7 s (`ref.raxml.log`) |
| Bootstrap | **Standard** (raxml-ng `--bootstrap`, full search per replicate, LG+G4; not NNI, not the fast preset), **20 replicates only** (10 array tasks of 2 replicates, 1 thread each, 1,201 to 1,450 s per task; `slurm/step5_bootstrap_joint.sbatch`, job 32504454). 20 replicates give support in steps of 5%. Support trees: `support.raxml.supportFBP` and `support.raxml.supportTBE`. |

Stability of the clade rule over the 20 bootstrap trees (MEASURED, `bootstrap/stability.tsv`, `bin/step5_bootstrap.py stability`; the 6 outgroups and the named leaf were passed as bounding leaves):

| Step | Replicate trees where the default rule gives a target | Target leaf set equals the best-tree target |
|---|---|---|
| sod_cuzn | 9 of 20 (45%) | 9 of 20 |
| sod_cu_only | 18 of 20 (90%) | 14 of 20 |
| ccs1 | 17 of 20 (85%) | 11 of 20 |

The `sod_cuzn` target is not stable: in 11 of 20 replicates the six Cu/Zn references do not form a region free of the outgroups and the named leaf. The last line of the tool output (heptaketide references and wA) belongs to the PKS tree and is not used here.

## 6. Targets and placement per step

Placement: `hmmbuild --symfrac 0` of the trimmed alignment, `hmmalign` of the 64,028 domains, epa-ng 0.3.8 with `--filter-acc-lwr 0.999 --filter-max 10000` (all placements kept), `upo_place assign --min-lwr 0.5 --max-pendant 1.0`, then `assign_steps --min-support 0.5`. Each step is assigned with its own clade file.

| Step | References isolated | Smallest side with the references | Target leaves | References / representatives in target |
|---|---|---|---|---|
| sod_cuzn | yes | 7 | 7 | 6 / 1 |
| sod_cu_only | yes | 197 | 249 | 4 / 245 |
| ccs1 | yes | 47 | 59 | 5 / 54 |

The targets share 0 leaves (MEASURED, `target_overlap.tsv`). Proteins that are `target` for more than one step: 0 of 64,028.

Counts of proteins with a row of the step (MEASURED, `joint_report/calls_per_step.tsv`; denominators: proteins with a row; genomes of 23,376):

| Step | Proteins with a row | Target | Other side | Unassigned (LWR < 0.5) | Not placed (extraction failure) | Assigned (assign_steps) | Genomes with a hit | Genomes with an assigned protein |
|---|---|---|---|---|---|---|---|---|
| sod_cuzn | 19,846 | 19,774 (99.6%) | 26 | 38 | 8 | 19,774 | 18,930 (81.0%) | 18,858 (80.7%) |
| sod_cu_only | 24,216 | 24,182 (99.9%) | 2 | 27 | 5 | 24,182 | 16,481 (70.5%) | 16,475 (70.5%) |
| ccs1 | 19,984 | 19,553 (97.8%) | 38 | 388 | 5 | 19,553 | 19,444 (83.2%) | 19,033 (81.4%) |

Hit pattern against the target of each step (`joint_report/hit_pattern_vs_target.tsv`; denominator 64,028 placed proteins): a protein with a row of step S lies in the target of S in 63,509 cases. Cross cases: 37 `ccs1` hits in the `sod_cu_only` target, 21 `sod_cuzn` hits in the `sod_cu_only` target, 2 `sod_cu_only` hits in the `ccs1` target, 2 `sod_cuzn` hits in the `ccs1` target. No target: 394 `ccs1`, 49 `sod_cuzn`, 32 `sod_cu_only` hits.

How to read this: the HMM hits are already separated by step, since no protein hits two steps. The tree adds a check that each protein sits in the block of its own step. For 99.2% of the placed proteins it does (63,509 of 64,028). It does not separate subfamilies inside a block. The `sod_cu_only` target is 249 of 322 leaves, so a `sod_cu_only` call means "in the large block that holds the four SOD4/5/6-type references". The label for this step is "family present" (PROPOSED), not "SOD5 ortholog".

Genomes by class (`joint_report/genomes_by_class.tsv`; denominator: genomes of the class): the largest gaps are in classes with few references.

| Class (genomes) | sod_cuzn hit | sod_cu_only hit | ccs1 hit |
|---|---|---|---|
| Sordariomycetes (5,981) | 5,825 | 5,870 | 5,821 |
| Eurotiomycetes (3,201) | 3,144 | 2,509 | 3,086 |
| Saccharomycetes (2,560) | 2,441 | 612 | 2,428 |
| Agaricomycetes (1,844) | **26** | 90 | **1** |
| Tremellomycetes (556) | 408 | 6 | 457 |
| Lecanoromycetes (478) | 342 | 439 | 338 |

## 7. The unchecked ROS candidate leaves (`refs/antioxidant_ros/candidate_tree_leaves.tsv`)

Five SOD picks were fetched from UniProt on 2026-11-27 (lengths equal the table: 5 of 5). They were screened and placed on the finished tree without becoming leaves (`slurm/place_extra.sbatch`; MEASURED, `sod_joint/extra_picks/`).

| Accession | Picked for | Phylum | Best HMM (score) | Call on the tree |
|---|---|---|---|---|
| A0A0C9MSW7 (Mucor ambiguus) | sod_cuzn | Mucoromycota | sod_cuzn (212.1) | unassigned for all three steps; best edge LWR 0.989 |
| A0A0L0HHV4 (Spizellomyces punctatus) | sod_cuzn | Chytridiomycota | sod_cuzn (145.2) | unassigned for all three |
| A0A067M5C9 (Botryobasidium botryosum) | sod_cu_only | Basidiomycota | sod_cuzn (197.6) | unassigned for all three |
| A0A0B7NQ85 (Parasitella parasitica) | sod_cu_only | Mucoromycota | sod_cuzn (155.8) | `sod_cu_only` target (LWR 0.883); other side for `sod_cuzn` and `ccs1`; pendant 1.10 |
| A0A0L0HUG3 (Spizellomyces punctatus) | sod_cu_only | Chytridiomycota | sod_cuzn (148.5) | unassigned for all three |

- **I could not verify any of the 5.** All 5 score best on the `sod_cuzn` HMM, including the 3 picked for `sod_cu_only`. None is a candidate at the `sod_cuzn` floor of 242.7 (scores 145.2 to 212.1). 4 of 5 are unassigned on this tree, with pendant lengths 0.60 to 0.85. The one placed call (A0A0B7NQ85) has a pendant length of 1.10. None of them is used as a boundary.
- These five proteins carry the UniProt name "Superoxide dismutase [Cu-Zn]" with EC 1.15.1.1 (REPORTED, the pick table). Their score lies below the floor of the census. If the UniProt annotation is correct, the `sod_cuzn` floor excludes the Cu/Zn SODs of these three phyla from the search (UNVERIFIED; function not checked).
- The 3 NOX picks of the same table belong to joint tree 2.

## 8. Timing and sizes (MEASURED)

| Stage | Time | Resources |
|---|---|---|
| Candidate folders (`pks_joint_candidates.py`) | 3.6 s | login shell |
| Extraction, 64,046 rows, 20,648 genomes | 9 min 42 s | 4 workers, samtools faidx per genome |
| mmseqs identity scan (0.5, 0.7, 0.8, 0.9) | 8 to 15 s each | 4 threads |
| Prepare (cluster, reps, mafft, clipkit, raxml-ng, clades), 322 leaves | 21 min 12 s (09:02:16 to 09:23:28); raxml-ng 1,226.7 s | 4 CPUs |
| Placement (hmmalign, epa-ng, assign) | 12 min (09:35:50 to 09:47:44) | 4 CPUs; epa-ng 64,028 queries |
| First, aborted prepare (919 leaves) | stopped after about 31 min of raxml-ng | 4 threads |

All stages ran inside my own 4-CPU session job on `intel` (job 32501967). New SLURM jobs stayed pending with reason `AssocGrpMemLimit` for over an hour (the account memory limit of 1 TB was reached by other jobs of the same user). I cancelled the pending jobs and ran locally. No CPU limit was exceeded.

Sizes: `domains.faa` 64,028 sequences; `ref_set.trim.afa` 322 x 405; `epa_result.jplace.gz` and `placements_detail.*.tsv` hold one row per protein and step.

## 9. Changes to shared code (this branch only)

- `slurm/step5_prepare_joint.sbatch`: `PC_SKIP_EXTRACT`, `PC_CLIPKIT_MODE`, `PC_CLIPKIT_G`; also writes the smart-gap trim for the record. Defaults unchanged.
- `slurm/step5_tree_joint.sbatch`: passes `PC_OUTGROUP_FA`.
- `slurm/step5_place_joint.sbatch`: `PC_PATHWAY_YAML` (a pathway file with steps of two pathways); the candidate and placement checks allow proteins listed in `extract_failures.tsv` (16 to 18 per tree). The PKS run had no failures.
- `bin/step5_joint.py report`: a protein with a row but no placement is counted as `not_extracted`, not an error; new last column in `calls_per_step.tsv`. `tests/test_step5_joint.py`: 14 passed.

## 10. Negative and unexpected results

- The 919-leaf tree with the default smart-gap trim was not feasible: 90.63% gaps and about 23 min per SPR round.
- A single trimmed alignment spans three families with 4.17 to 5.85 substitutions per site between them. The inter-family branches carry no information.
- Agaricomycetes: 26 of 1,844 genomes have a `sod_cuzn` row and 1 has a `ccs1` row (MEASURED). The cause is not tested. The five unverified picks suggest the `sod_cuzn` floor is high for Basidiomycota, Mucoromycota and Chytridiomycota (section 7). Whether basidiomycete CCS exists under this HMM is UNVERIFIED.
- 18 of 64,046 candidate rows have no domain (extraction failures); they are not placed.

## 11. Not done here

- More than 20 bootstrap replicates, or a second tree with other named leaves.
- A larger representative cap (all 897 clusters).
- A tree without outgroups.
- Subfamily separation inside the `sod_cu_only` block.
- A check of the 394 `ccs1` and 49 `sod_cuzn` rows that lie in no target.

## 12. Open decisions for the owner

1. Outgroup rule (section 4): the 6 non-fungal SODs, or none.
2. Trim: `gappy -g 0.9` for this tree (section 5), or the smart-gap default with a smaller representative set.
3. Whether the `sod_cuzn` floor of 242.7 should be lowered or a sixth reference added from Basidiomycota, Mucoromycota or Chytridiomycota (section 7).
4. Whether the `sod_cu_only` target (249 of 322 leaves) is acceptable as a "family present" label.

## Update after the owner decisions of 2026-11-27 (PROVISIONAL)

- **Outgroups dropped (decision 1).** The outgroup leaves stay in this tree as unlabelled leaves; the clade rule and the assignment were re-run (no new tree). Targets, counts and stability without outgroups: `2026-11-27-ros-metal-placement-no-outgroup.md`. The sections above describe the run with outgroups and are kept as a record. Rooting: none (unrooted).
- **Deviations from the melanin method (decision 2), kept:** `clipkit gappy -g 0.9` instead of smart-gap (SOD, NOX, P1B; the NRPS tree used smart-gap) and, for the NOX tree, a step-stratified draw of representatives instead of a phylum-only draw.
- **Labels (decision 3):** `results/step5/ros_metal/step_labels.tsv`. `ferric_reductase`, `cu_atpase_p1b` and `nrps_ferrichrome_type` are "family present".
- **Bootstrap (decision 6):** the 20 standard replicates above are kept as a record. NNI bootstrap (`--opt-topology nni`) is used for new trees (the multicopper oxidase tree). No new tree was built for this tree, so no NNI run was made here.
