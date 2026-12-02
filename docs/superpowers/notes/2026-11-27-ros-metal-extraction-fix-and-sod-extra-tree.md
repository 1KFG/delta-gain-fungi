---
title: "Extraction fix, re-placement of the ROS/metal trees, SOD tree with the extra hits, and the stability rule for labels"
subtitle: "Owner decisions of 2026-11-27. PROVISIONAL; the sod_cuzn floor stays 242.7."
date: 2026-11-27
---

::: {.callout-important}
## Status and limits

- Labels: MEASURED = from a file or log named here; PROPOSED = a choice; UNVERIFIED = not checked. All PROVISIONAL. **No floor or rule table was changed.** A floor is only PROPOSED (section 4).
- The five trees SOD (0.5 record), NOX, P1B, NRPS and MCO 0.7 were **not rebuilt** after the extraction fix. Their representative leaves still carry the sequences of the old extraction. Section 2 counts how many. Only the new SOD tree (section 3) was built with the fixed extraction.
- Stability (bootstrap) of the five old trees is unchanged: the tree files and bootstrap trees are the same.
:::

## 1. Extraction fix (code)

`bin/step5_place.py extract` can read each protein from the file the search read: `--proteins-manifest <chunk manifest> --aliases prefix_aliases.tsv` (`load_path_map`, `fetch_tag_file`). The ids of the six re-annotated genomes carry the alias prefix; the manifest lists the new locustag; the alias file joins them. The files are plain gzip without an index, so each file is read once and the wanted ids are kept. Checks: a hit end beyond the protein length is a failure (`hit_end_exceeds_protein_length`, no silent clamp); a missing id is `id_not_in_protein_file`; a genome not in the manifest is `genome_not_in_manifest`. The summary JSON lists failures by cause. Unit test: `tests/test_step5_extract_manifest.py` (passes with `tests/test_step5_joint.py`: 15 passed). `slurm/extract_only.sbatch` takes `PC_MANIFEST` and `PC_ALIASES`.

## 2. Re-extraction and re-placement of the existing trees (MEASURED)

Folders `sod_fix`, `nox_fix`, `p1b_fix`, `nrps_fix`, `mco07_fix` (old folders kept). Tree, model, references and no-outgroup clade files unchanged. Table: `results/step5/ros_metal/extraction_fix_before_after.tsv`.

**Failures now extracted (the 284 failed rows).**

| Tree | Failures before | Failures after | Domains whose sequence differs from the old extraction |
|---|---|---|---|
| SOD (64,046 rows) | 18 | 0 | 104 |
| NRPS (34,177) | 16 | 0 | 59 |
| P1B (66,944) | 63 | 0 | 170 |
| NOX (248,282) | 148 | 0 | 466 |
| MCO 0.7 (47,232) | 13 | **15** | 100 |

Of the 284 failed rows (SOD 18 + NRPS 16 + P1B 63 + NOX 148 + MCO 13; the same 13 MCO rows are counted again for the 0.5 MCO tree and the Fet3-only tree), 258 distinct proteins: **all 258 now extract** (the 13 MCO proteins are `ferroxidase_fet3` rows). The MCO tree has 15 *new* failures: `laccase_abr2` rows of the melanin search (2026-11-24 15:25; 12 `hit_end_exceeds_protein_length`, 3 `id_not_in_protein_file`). Their genome protein files were rewritten on 2026-11-26 02:21 to 02:45, after the melanin search, so the current file no longer holds the protein that hit. The old extraction (seqdb) had returned some sequence for them. UNVERIFIED: their sequence in the file the melanin search read. 20 `laccase_abr2` rows are in genomes whose file is newer than the melanin search (15 fail; 5 extract from a file that may differ).

**Representatives with a different sequence (trees not rebuilt).** Leaves that are representatives (outgroups excluded): SOD 28 of 300; NRPS 53 of 182; P1B 66 of 300; NOX 63 of 300; MCO 0.7 13 of 300. Reference, decoy and named leaves come from UniProt files (`refs/`, `inputs_*/`), not from seqdb; they need no check.

**Before and after per step** (rows with a hit; placed; rows in the target; genomes with a protein in the target; denominators are the rows of the step). Before = no-outgroup assignment of the old run (`no_outgroup/assign.*`), after = the re-placement.

| Tree | Step | Rows | Placed before | In target before | Genomes before | Placed after | In target after | Genomes after |
|---|---|---|---|---|---|---|---|---|
| SOD | sod_cuzn | 19,846 | 19,838 | 19,783 | 18,867 | 19,846 | 19,814 | 18,898 |
| SOD | sod_cu_only | 24,216 | 24,211 | 24,182 | 16,475 | 24,216 | 24,189 | 16,478 |
| SOD | ccs1 | 19,984 | 19,979 | 19,941 | 19,407 | 19,984 | 19,984 | 19,444 |
| NOX | nox_a | 12,302 | 12,301 | 12,276 | 11,893 | 12,302 | 12,302 | 11,919 |
| NOX | nox_b | 8,904 | 8,901 | 8,879 | 8,823 | 8,904 | 8,904 | 8,848 |
| NOX | ferric_reductase | 229,497 | 229,353 | 208,800 | 22,710 | 229,497 | 208,881 | 22,719 |
| P1B | cu_atpase_p1b | 46,534 | 46,485 | 46,485 | 22,862 | 46,534 | 46,534 | 22,875 |
| P1B | pca1_cd_atpase | 21,516 | 21,490 | 20,423 | 13,219 | 21,516 | 20,458 | 13,234 |
| NRPS | nrps_fusarinine_type | 8,845 | 8,838 | 8,815 | 8,039 | 8,845 | 8,838 | 8,062 |
| NRPS | nrps_coprinoferrin_type | 687 | 685 | 677 | 664 | 687 | 687 | 674 |
| MCO 0.7 | laccase_abr2 | 9,631 | 9,631 | 1,154 | 1,128 | 9,616 | 1,154 | 1,128 |
| MCO 0.7 | mco_abr1 | 1,918 | 1,918 | 1,915 | 1,895 | 1,918 | 1,915 | 1,895 |
| MCO 0.7 | laccase_diphenol | 402 | 402 | 402 | 215 | 402 | 402 | 215 |

(`nrps_ferrichrome_type`, `ferroxidase_fet3`: no clade, rows unchanged.) Changes are small: the in-target counts move by 0 to 81 rows per step (ferric_reductase +81, pca1_cd_atpase +35, sod_cuzn +31, ccs1 +43); the genome counts move by 0 to 40. **No label changes** from the re-placement. Ferric reductase without NOX-type hits after the fix: 229,497 rows, 6,460 NOX-type (was 6,437), 223,037 without (was 223,060); genomes 23,034 with a hit, 22,960 after the exclusion (same).

## 3. SOD tree with representatives of the extra hits (new tree; old SOD tree kept as record)

Candidate set: the 64,046 rows of `sod_cuzn`, `sod_cu_only` and `ccs1`, plus 2,867 extra rows of the `sod_cuzn` HMM that score 140 to 242.7 in Basidiomycota (1,959), Mucoromycota (772) and Chytridiomycota (136) (`sod_floor_check/extra_ids_140.txt`); they enter as rows of `sod_cuzn` (so this tree's `sod_cuzn` rows are 22,713; the floor itself is unchanged). 66,912 proteins; all extracted with the fixed extraction (0 failures). Same method: mmseqs 0.5 (817 clusters), step-stratified draw with the extras as their own group, gappy 0.9, raxml-ng (2 starts, 8 threads; 497 s; logL -100,261.8), no outgroup, NNI bootstrap 100 replicates. Folder `sod2_joint/`.

**Sampling.** Clusters: sod_cu_only 638, ccs1 154, extras 22, sod_cuzn 3. Draw (cap 300; 299 drawn): sod_cuzn 3 of 3, extras 22 of 22, ccs1 137 of 154, sod_cu_only 137 of 638. The 22 extra clusters hold 20 Basidiomycota, 6 Mucoromycota and 6 Chytridiomycota extras (clusters can mix phyla), all with their representative in the tree: **2,867 of 2,867 extra rows (100%) lie in a cluster with a leaf**; by phylum 1,959 of 1,959, 772 of 772, 136 of 136. (With the fixed sequences the original `sod_cuzn` domains form 3 clusters, not 25: the old extraction had inflated their diversity.) Tree: 315 leaves, 388 columns, 53.0% gaps.

**Extra hits in the `sod_cuzn` target** (target 23 leaves of 315: 6 references, 17 representatives; `sod2_joint/extra_analysis.txt`):

| Phylum | Genomes of the phylum | Extra rows | In target | Share | Genomes with an extra row | Genomes with an extra row in target |
|---|---|---|---|---|---|---|
| Basidiomycota | 3,242 | 1,959 | 1,675 | 85.5% | 1,420 | 1,380 (42.6% of genomes) |
| Mucoromycota | 292 | 772 | 406 | 52.6% | 288 | 282 (96.6%) |
| Chytridiomycota | 83 | 136 | 120 | 88.2% | 54 | 54 (65.1%) |
| All three | 3,617 | 2,867 | 2,201 | 76.8% | | |

The original rows (19,846): 19,846 in the target (100%). With the representatives in the tree, 76.8% of the extra rows place in the target (on the old SOD tree: 877 of 1,959 Basidiomycota, 66 of 772 Mucoromycota, 3 of 136 Chytridiomycota). 666 extra rows (23.2%) place outside the target.

**Stability of the target** (NNI, 100 trees, `bootstrap_nni/stability.tsv`; 25 tasks of 4 replicates, 104 to 147 s per task): `sod_cuzn` target exists in **92 of 100** trees (old tree: 9/20 standard; 12/20 without outgroups); median Jaccard index with the best target 0.74; the leaf set equals the best-tree set in 0 of 100 (the representatives next to the references change). `sod_cu_only` 84 of 100; `ccs1` 98 of 100.

**Pendant length** (placements of the `sod_cuzn` step; `sod2_joint/extra_analysis.txt`): extra hits median 0.343, 95th percentile 0.654 (Basidiomycota 0.336 / 0.572; Mucoromycota 0.370 / 0.672; Chytridiomycota 0.700 / 0.857); original hits median 0.164, 95th percentile 0.280 (original Basidiomycota 0.229 / 0.365). No placement has a pendant above 1.0 in either set. The extra hits sit about twice as far from the nearest leaf as the original hits.

**Fold alignment.** Share of the extra hits with at least 70% of the `sod_cuzn` HMM (154 states) covered by the hit: 2,835 of 2,867 (98.9%): Basidiomycota 1,929 of 1,959 (98.5%), Mucoromycota 771 of 772 (99.9%), Chytridiomycota 135 of 136 (99.3%). Original hits: 19,846 of 19,846 (100%) (`sod_floor_check/fold_coverage.tsv`).

**The five ROS picks on the new tree** (`sod2_joint/extra_picks/`): in the `sod_cuzn` target: A0A067M5C9 (Basidiomycota, picked for `sod_cu_only`), A0A0L0HHV4 (Chytridiomycota) and A0A0C9MSW7 (Mucoromycota); outside it: A0A0B7NQ85 and A0A0L0HUG3 (both picked for `sod_cu_only`; pendant 0.64 and 0.81). Three of five fall in the target (on the old tree: none in the `sod_cuzn` target). Their function is UNVERIFIED.

**Floor (PROPOSED only).** Nothing changed (242.7). The extra hits are SOD-fold hits (98.9% cover the HMM), most place in the target when representatives exist, and the target is stable in 92 of 100 NNI trees. This supports the proposal of 140 made in `2026-11-27-ros-metal-sod-floor-decoy-check.md`. The owner decides.

## 4. Stability rule for target labels (owner decision 4; PROVISIONAL)

Rule: `target` if the target holds at most 90% of the tree leaves, the target exists in at least 80% of the bootstrap trees, and at least 50% of the step's proteins hit no other step of the tree; otherwise "family present". Flag a step whose median Jaccard index of the replicate targets with the best target is below 0.5; keep the label. Script `curation_scripts/ros_metal_placement/label_rule.py`; table `results/step5/ros_metal/step_labels.tsv` (the earlier table is `step_labels_prior.tsv`). Bootstrap used: NNI 100 for `sod2_joint` and `mco07_joint`; the standard 20 replicates (no outgroups) for NOX, P1B and NRPS.

| Step | Tree | Target leaves | Leaf fraction | Bootstrap trees with target | Exclusive proteins | Median Jaccard | Label |
|---|---|---|---|---|---|---|---|
| sod_cuzn | sod2 | 23 of 315 | 7.3% | 92% | 100% | 0.74 | target |
| sod_cu_only | sod2 | 140 of 315 | 44.4% | 84% | 100% | 0.99 | target |
| ccs1 | sod2 | 143 of 315 | 45.4% | 98% | 100% | 0.99 | target |
| nox_a | nox | 7 of 330 | 2.1% | 100% | 100% | 1.00 | target |
| nox_b | nox | 6 of 330 | 1.8% | 100% | 72.8% | 0.83 | target |
| ferric_reductase | nox | 290 of 330 | 87.9% | 20% | 98.9% | 0.93 | family present |
| cu_atpase_p1b | p1b | 310 of 311 | 99.7% | 100% | 97.6% | 1.00 | family present |
| pca1_cd_atpase | p1b | 153 of 311 | 49.2% | 100% | 94.9% | 0.93 | target |
| nrps_ferrichrome_type | nrps | none | | 30% | 100% | | family present |
| nrps_fusarinine_type | nrps | 7 of 215 | 3.3% | 100% | 100% | 1.00 | target |
| nrps_coprinoferrin_type | nrps | 18 of 215 | 8.4% | 100% | 100% | 0.62 | target |
| laccase_abr2 | mco07 | 9 of 330 | 2.7% | 100% | 100% | 1.00 | target |
| mco_abr1 | mco07 | 37 of 330 | 11.2% | 100% | 86.5% | 0.88 | target |
| laccase_diphenol | mco07 | 4 of 330 | 1.2% | 100% | 100% | 1.00 | target |
| ferroxidase_fet3 | mco07 | none | | 27% | 99.3% | | family present |

- **Labels that change under the rule (against `step_labels_prior.tsv`):** `sod_cuzn` "tree region (10 leaves)" stays a target region on the new SOD tree (it would be "family present" on the old tree: 60% of bootstrap trees); `sod_cu_only` changes from "family present" (249 of 322 leaves, old tree) to target (140 of 315 leaves, new tree); `nrps_coprinoferrin_type` stays a target. No other label changes.
- **nox_a, nox_b, pca1_cd_atpase** (accepted by the owner regardless) all pass the rule. `cu_atpase_p1b` fails the 90% leaf rule (99.7%), `ferric_reductase` fails the bootstrap rule (20%), `nrps_ferrichrome_type` and `ferroxidase_fet3` have no target. No step carries the Jaccard flag (the lowest median is 0.62, `nrps_coprinoferrin_type`; `sod_cuzn` 0.74).
- The exclusive-share column counts proteins that hit one step only among the steps of the tree.

## 5. Not done

- Rebuilding the NOX, P1B, NRPS and MCO trees with the fixed extraction (their representatives carry the old sequences; counts in section 2).
- The 15 `laccase_abr2` rows of the melanin search whose protein file changed afterwards.
- Applying any floor.
