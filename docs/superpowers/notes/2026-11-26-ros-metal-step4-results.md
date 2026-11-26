---
title: "Census steps 3 and 4: full BFD search for antioxidant/ROS and metal pathways"
subtitle: "Timing, candidate counts per step, checks, and steps that need placement"
date: 2026-11-26
---

::: {.callout-important}
## Status and limits

- All results are PROVISIONAL. Every pathway file has `verified: false`. The owner accepted all step 2 floors as PROVISIONAL on 2026-11-26.
- The rows are HMM hits at or above the step `min_score`. They are candidates, not orthologs. Placement (step 5) was not done. No function and no pathway presence is claimed.
- The search used one merged table of 64 steps (30 antioxidant_ros, 34 metal) and one HMM folder. Parked steps (`frmsr`, `sidg_fsc_acetyltransferase`, `mt_type8`) were not searched (section 1).
- Chunk size differs from the melanin run: 2,000 genomes per chunk (12 jobs), not 4,000 (6 jobs). Reason in section 2. The genome set and order are the same.
- Jobs ran on `intel`, not `short`. Job elapsed times were 1 h 50 min to 1 h 56 min for the 11 full chunks, above the 1 to 1.5 h target.
- The full-search check passes only after a sixth alias row was added (genome F3547434). The shared alias file of the owner has 5 rows. The sixth row lives in `prefix_aliases.ros_metal.tsv` and needs an owner decision (section 3).
- 23 of 64 steps have a candidate in 90% or more of the 23,376 genomes. For these, the candidate count is not a presence count (section 5).
- Labels: MEASURED is read from a file named in the text. PROPOSED is a choice or an estimate. UNVERIFIED is not checked.
:::

Record with commands and job table: `analysis/pathway_census/results/search/ros_metal_full/RUN.md`. Full script output: `summary.txt` in the same folder.

## 1. What was searched

| Item | Value (MEASURED) |
|---|---|
| ROS table | 30 rows, sha256 `195389b3...d5612a01`, equals the value given by the owner. The file has CR LF line endings; the merge removed the CR. No value changed. |
| Metal table | 34 rows, sha256 `e9eac581...59279d67`, equals the value given by the owner. |
| Merged table | 64 rows, 64 distinct step ids, sha256 `4540b645ebc2fff4d4342d3cdda2f7169f8a351b8c13cc5d1cbac80a60a9c3b0`. |
| HMM folder | 64 files copied from the two worktrees. The step set equals the table step set. sha256 list in `hmms_all.sha256`. |
| Parked steps | No HMM file for `frmsr`, `sidg_fsc_acetyltransferase` or `mt_type8` exists in the source folders. Nothing was deleted. The search takes its steps from the table, so a stray file would not have been searched. |

## 2. Timing (step 3) and chunk size

- Timing job 32483838 (`short`, node r43, 200 genomes, 16 CPUs): 447 s script time, 7 min 31 s elapsed, MaxRSS 2.2 GB, 2,099,680 proteins, 20,000 candidate rows. The 58 cheap steps took 4.2 to 6.7 s each; `ycf1_abcc` took 35.3 s.
- Projection (PROPOSED): 4,470 s (75 min) for 2,000 genomes on a ryzen node; 149 min for 4,000 genomes. The melanin run on `intel` ran 1.5 times slower than its ryzen projection, so I expected 2 to 3.7 h for 4,000 genomes. That is far above 1 to 1.5 h and above the 2 h limit of `short`. I chose 2,000 genomes per chunk.
- Result (MEASURED): script time 6,609 to 6,965 s for the 11 full chunks (ratio 1.48 to 1.56 to the ryzen projection). Job elapsed 1:50:23 to 1:56:10; the last chunk (1,376 genomes) 1:19:40. MaxRSS 12.3 to 12.6 GB. The chunk size was still about 20 to 25 min above the target; a chunk of about 1,500 genomes would project to about 85 min (PROPOSED, linear scaling). I did not rerun.
- Partition `intel`, array 32483945, throttle 6, `--mem=64G`, `--time=04:00:00`. All 12 tasks COMPLETED. Wall time 3 h 48 min in two waves.

## 3. Checks

| Check | Result (MEASURED, `summary.txt`) |
|---|---|
| Searched lists | 12 files; union 23,376 genomes; 0 duplicates; 0 missing; 0 extra against `has_proteins` in `genomes.tsv.zst` |
| Status | all 23,376 `searched` |
| Proteins searched | 244,453,517 (melanin full search 244,451,875; difference +1,642) |
| Bad id prefixes before alias | 44,668 proteins in 6 genomes |
| Bad id prefixes after alias | 0 |
| Candidate prefixes without a genome | 0 after alias (60 rows with the 5-row alias file) |

The sixth genome is F3547434 (*Arxiozyma pintolopesii* RIM, 4,968 proteins). Its protein file was rewritten on 2026-11-26 at 01:48, after the melanin search. All 4,968 ids carry the prefix F201F649, which is not in `genomes.corrected.tsv.zst`. The genome was searched in full. The 60 candidate rows with this prefix are assigned to F3547434 through `prefix_aliases.ros_metal.tsv`. UNVERIFIED: that no other protein file changed after the search started. Owner decision: add the row to the shared alias file and the corrected genome table. The five other genomes have the same protein counts as in the melanin run (39,700 proteins).

## 4. Candidates per step

Rows = (protein, step) pairs at or above `min_score`. Projection = rows of the 200-genome timing chunk x 116.88 (PROPOSED). Ratio = observed / projection. Rows equal unique proteins within each step for all 64 steps (MEASURED, `candidates_per_step.tsv`).

| Pathway | Step | min_score | Rows | Genomes with a row | % of 23,376 | Projection (timing chunk) | Ratio |
|---|---|---|---|---|---|---|---|
| antioxidant_ros | gst_family | 20.9 | 349,003 | 23,194 | 99.2 | 330,303 | 1.06 |
| antioxidant_ros | grx_monothiol | 22.2 | 105,006 | 23,245 | 99.4 | 105,543 | 0.99 |
| antioxidant_ros | trx | 100.8 | 68,097 | 22,777 | 97.4 | 65,803 | 1.03 |
| antioxidant_ros | prx5 | 108.6 | 47,516 | 22,422 | 95.9 | 42,544 | 1.12 |
| antioxidant_ros | cat_small | 519.0 | 41,731 | 20,888 | 89.4 | 39,038 | 1.07 |
| antioxidant_ros | sod_mn | 292.1 | 34,968 | 21,674 | 92.7 | 35,064 | 1.00 |
| antioxidant_ros | gpx | 112.0 | 32,144 | 22,494 | 96.2 | 33,895 | 0.95 |
| antioxidant_ros | prx_1cys | 283.5 | 31,941 | 21,589 | 92.4 | 31,441 | 1.02 |
| antioxidant_ros | yhb1 | 313.6 | 27,377 | 17,298 | 74.0 | 25,714 | 1.06 |
| antioxidant_ros | grx_dithiol | 110.2 | 25,627 | 21,401 | 91.6 | 26,649 | 0.96 |
| antioxidant_ros | msra | 129.9 | 24,271 | 22,206 | 95.0 | 23,376 | 1.04 |
| antioxidant_ros | sod_cu_only | 66.9 | 24,216 | 16,481 | 70.5 | 24,194 | 1.00 |
| antioxidant_ros | ccp | 406.2 | 23,777 | 21,588 | 92.4 | 24,194 | 0.98 |
| antioxidant_ros | aox | 237.8 | 23,209 | 19,404 | 83.0 | 21,740 | 1.07 |
| antioxidant_ros | gsh1 | 622.4 | 22,773 | 22,022 | 94.2 | 22,908 | 0.99 |
| antioxidant_ros | msrb | 115.0 | 22,133 | 21,303 | 91.1 | 22,675 | 0.98 |
| antioxidant_ros | gsh2 | 322.2 | 21,941 | 21,327 | 91.2 | 22,675 | 0.97 |
| antioxidant_ros | alo1 | 313.7 | 21,556 | 20,699 | 88.5 | 21,740 | 0.99 |
| antioxidant_ros | trr | 552.1 | 21,190 | 18,837 | 80.6 | 22,090 | 0.96 |
| antioxidant_ros | sod_cuzn | 242.7 | 19,846 | 18,930 | 81.0 | 20,805 | 0.95 |
| antioxidant_ros | egt1 | 388.4 | 18,866 | 15,624 | 66.8 | 17,181 | 1.10 |
| antioxidant_ros | glr | 685.0 | 16,303 | 15,576 | 66.6 | 16,480 | 0.99 |
| antioxidant_ros | katg | 1184.5 | 14,978 | 10,985 | 47.0 | 14,376 | 1.04 |
| antioxidant_ros | cat_large_l1 | 1180.7 | 12,347 | 11,677 | 50.0 | 12,389 | 1.00 |
| antioxidant_ros | nox_a | 1035.7 | 12,302 | 11,919 | 51.0 | 10,753 | 1.14 |
| antioxidant_ros | prx_typical_2cys | 306.2 | 10,595 | 8,436 | 36.1 | 13,091 | 0.81 |
| antioxidant_ros | nox_b | 1022.1 | 8,904 | 8,848 | 37.9 | 8,766 | 1.02 |
| antioxidant_ros | cat_large_l2 | 1150.0 | 8,253 | 8,046 | 34.4 | 8,298 | 0.99 |
| antioxidant_ros | prx_q | 143.2 | 7,394 | 7,084 | 30.3 | 8,766 | 0.84 |
| antioxidant_ros | srx | 86.3 | 6,153 | 5,956 | 25.5 | 8,415 | 0.73 |
| copper | ctr_transporter | 46.0 | 78,608 | 22,874 | 97.9 | 77,491 | 1.01 |
| copper | cu_atpase_p1b | 496.5 | 46,534 | 22,875 | 97.9 | 46,051 | 1.01 |
| copper | ccs1 | 84.5 | 19,984 | 19,444 | 83.2 | 19,051 | 1.05 |
| copper | atx1 | 75.6 | 19,455 | 18,434 | 78.9 | 19,285 | 1.01 |
| heavy_metal_detox | ycf1_abcc | 436.3 | 217,257 | 23,097 | 98.8 | 210,501 | 1.03 |
| heavy_metal_detox | hmt1_abcb | 520.3 | 61,581 | 22,207 | 95.0 | 61,128 | 1.01 |
| heavy_metal_detox | acr3_arsenite_efflux | 102.4 | 25,056 | 19,568 | 83.7 | 25,129 | 1.00 |
| heavy_metal_detox | pca1_cd_atpase | 296.9 | 21,516 | 13,959 | 59.7 | 20,922 | 1.03 |
| heavy_metal_detox | arr2_arsenate_reductase | 35.8 | 5,418 | 4,954 | 21.2 | 6,195 | 0.87 |
| heavy_metal_detox | phytochelatin_synthase | 280.9 | 1,307 | 1,087 | 4.7 | 701 | 1.86 |
| manganese_nickel_cobalt | nramp_smf | 591.5 | 29,265 | 16,821 | 72.0 | 30,856 | 0.95 |
| manganese_nickel_cobalt | nicot_nic1 | 142.8 | 15,504 | 15,006 | 64.2 | 13,441 | 1.15 |
| metallothionein | mt_cmt_cryptococcus | 162.2 | 446 | 206 | 0.9 | 234 | 1.91 |
| metallothionein | mt_type11_yarrowia | 91.3 | 89 | 58 | 0.2 | 0 | not defined (0 in chunk) |
| siderophore_iron | ferric_reductase | 118.9 | 229,497 | 23,034 | 98.5 | 226,397 | 1.01 |
| siderophore_iron | sit_transporter | 406.8 | 146,171 | 21,278 | 91.0 | 138,620 | 1.05 |
| siderophore_iron | iron_permease_ftr1 | 236.4 | 42,970 | 21,916 | 93.8 | 44,064 | 0.98 |
| siderophore_iron | ferroxidase_fet3 | 601.3 | 35,539 | 20,672 | 88.4 | 36,467 | 0.97 |
| siderophore_iron | vit_ccc1 | 32.6 | 34,135 | 21,273 | 91.0 | 32,726 | 1.04 |
| siderophore_iron | sidh_mevalonyl_coa_hydratase | 264.5 | 24,891 | 12,792 | 54.7 | 21,740 | 1.14 |
| siderophore_iron | nrps_ferrichrome_type | 282.9 | 24,645 | 13,388 | 57.3 | 22,441 | 1.10 |
| siderophore_iron | n5_transacylase_sidf | 211.8 | 20,805 | 13,072 | 55.9 | 20,688 | 1.01 |
| siderophore_iron | orn_n5_monooxygenase | 316.7 | 15,318 | 14,660 | 62.7 | 13,792 | 1.11 |
| siderophore_iron | n5_acetyltransferase_sidl | 227.6 | 12,863 | 12,598 | 53.9 | 11,454 | 1.12 |
| siderophore_iron | sidi_mevalonyl_coa_ligase | 789.6 | 10,910 | 10,739 | 45.9 | 9,467 | 1.15 |
| siderophore_iron | nrps_fusarinine_type | 546.8 | 8,845 | 8,068 | 34.5 | 8,065 | 1.10 |
| siderophore_iron | fet4_low_affinity | 260.3 | 7,912 | 6,318 | 27.0 | 7,597 | 1.04 |
| siderophore_iron | nis_rhizoferrin_synthetase | 151.0 | 3,788 | 2,683 | 11.5 | 2,805 | 1.35 |
| siderophore_iron | ferritin | 205.1 | 762 | 432 | 1.8 | 0 | not defined (0 in chunk) |
| siderophore_iron | nrps_coprinoferrin_type | 497.1 | 687 | 674 | 2.9 | 468 | 1.47 |
| zinc | zip_zrt_uptake | 132.0 | 82,460 | 22,913 | 98.0 | 80,063 | 1.03 |
| zinc | zng1 | 247.6 | 21,921 | 21,330 | 91.2 | 21,155 | 1.04 |
| zinc | cdf_zrc1 | 283.6 | 14,929 | 12,491 | 53.4 | 16,714 | 0.89 |
| zinc | pra1_zincophore | 282.8 | 11,886 | 11,670 | 49.9 | 10,987 | 1.08 |

Totals (MEASURED): 2,397,371 rows; 2,365,831 unique proteins; 23,333 genomes (99.8%) with a row in any step. Projection 2,337,600 (ratio 1.03).
Per pathway: antioxidant_ros 1,104,417 rows (23,331 genomes); siderophore_iron 619,738 (23,144); heavy_metal_detox 332,135 (23,117); copper 164,581 (23,093); zinc 131,196 (23,038); manganese_nickel_cobalt 44,769 (21,376); metallothionein 535 (264).

## 5. What is notable (counts only)

**Comparison with the timing projection.** 57 of 64 steps are within 0.80 to 1.25 of the projection. Outside that range (MEASURED):

| Step | Rows | Projection | Ratio |
|---|---|---|---|
| srx | 6,153 | 8,415 | 0.73 |
| phytochelatin_synthase | 1,307 | 701 | 1.86 |
| mt_cmt_cryptococcus | 446 | 234 | 1.91 |
| nis_rhizoferrin_synthetase | 3,788 | 2,805 | 1.35 |
| nrps_coprinoferrin_type | 687 | 468 | 1.47 |
| ferritin | 762 | 0 | not defined |
| mt_type11_yarrowia | 89 | 0 | not defined |

The steps with small counts (up to 1,307 rows) are the ones where one 200-genome chunk gave 0 to 6 rows. This limit is the same as in the melanin note.

**Steps with zero rows.** None in the full search. The two steps with 0 rows in the timing chunk (`ferritin`, `mt_type11_yarrowia`) have 762 and 89 rows.

**Steps with very few rows.** `mt_type11_yarrowia` 89 rows in 58 genomes (0.2%); all rows are in class Dipodascomycetes (MEASURED, `top_classes_per_step.tsv`). Scores 91.5 to 113.5 against a floor of 91.3 (the lowest leave-one-out score of 2 references). `mt_cmt_cryptococcus` 446 rows in 206 genomes; all rows in Tremellomycetes. `ferritin` 762 rows in 432 genomes (1.8%); the top classes are Mucoromycetes (360), Mortierellomycetes (254), Basidiobolomycetes (80). `nrps_coprinoferrin_type` 687 rows in 674 genomes, all in Agaricomycetes. `phytochelatin_synthase` 1,307 rows in 1,087 genomes (4.7%); top classes Mucoromycetes 296, Microbotryomycetes 264, Mortierellomycetes 170. I did not test whether these taxon patterns are real or an artifact of the floor.

**Steps with a hit in 90% or more of the genomes.** These need placement or a composition rule before a presence call (PROPOSED). Genomes with a row, in percent of 23,376: grx_monothiol 99.4; gst_family 99.2; ycf1_abcc 98.8; ferric_reductase 98.5; zip_zrt_uptake 98.0; ctr_transporter 97.9; cu_atpase_p1b 97.9; trx 97.4; gpx 96.2; prx5 95.9; msra 95.0; hmt1_abcb 95.0; gsh1 94.2; iron_permease_ftr1 93.8; sod_mn 92.7; prx_1cys 92.4; ccp 92.4; grx_dithiol 91.6; gsh2 91.2; zng1 91.2; msrb 91.1; sit_transporter 91.0; vit_ccc1 91.0. That is 23 of 64 steps. A further 8 steps are at 80 to 90%: cat_small 89.4; alo1 88.5; ferroxidase_fet3 88.4; acr3_arsenite_efflux 83.7; ccs1 83.2; aox 83.0; sod_cuzn 81.0; trr 80.6.
Rows per genome are large for some of these (MEASURED, rows / genomes with a row): gst_family 15.0; ycf1_abcc 9.4; ferric_reductase 10.0; grx_monothiol 4.5; sit_transporter 6.9. They are multigene families, and a row means at least one protein above the floor.

**Floors that sit low or below a decoy (step 2 tables).** The step 2 summaries list decoys or other-step references at or above the floor for: gst_family (3 decoys, floor 20.9, highest decoy 73.5); grx_monothiol (floor 22.2); trx (Q9USR1 113.3, floor 100.8); sod_mn (A0A1D8PQH5 313.0, floor 292.1); cat_small (Q4WZ63 562.8, floor 519.0); ccp (Q4PD66 409.2, floor 406.2); sit_transporter (3 decoys at 496.4 to 640.0, floor 406.8); hmt1_abcb (P40416 537.2, floor 520.3); n5_transacylase_sidf (A0A084API4 553.1, floor 211.8); nrps_ferrichrome_type (Q4WF61 301.8, floor 282.9). Three steps have the floor set by one decoy score: nis_rhizoferrin_synthetase (151.0), arr2_arsenate_reductase (35.8), pca1_cd_atpase (296.9). I did not recompute decoy scores here. Of these, gst_family, grx_monothiol, trx, sod_mn, cat_small, ccp, sit_transporter and hmt1_abcb also have 90% or more of genomes with a row, 89% for cat_small. For these the count has no meaning for presence without a decoy-aware placement.

**Proteins that hit more than one step.** MEASURED: 2,334,292 proteins hit one step, 31,538 hit two, 1 hits three. The pairs with more than 100 proteins:
- grx_dithiol and grx_monothiol: 25,613 proteins (grx_dithiol has 25,627 rows, so 99.9% of its rows are on proteins that also hit grx_monothiol). The two HMMs do not separate these proteins by score.
- ferric_reductase and nox_b: 2,421 proteins (nox_b has 8,904 rows).
- grx_monothiol and trx: 1,871.
- cu_atpase_p1b and pca1_cd_atpase: 1,106 (pca1_cd_atpase has 21,516 rows).
- ctr_transporter and ferric_reductase: 165.
The three-step protein and the smaller pairs are in `step_combinations.tsv`.

## 6. Negative results

- No step has 0 rows.
- No step is limited to a single genome. The smallest are `mt_type11_yarrowia` (58 genomes), `mt_cmt_cryptococcus` (206), `ferritin` (432).
- The full-search check failed at first against the owner alias file (6th genome, section 3).

## 7. Not done here

- No placement, no tree, no biology claim, no pathway completeness rule.
- No cutoff was changed. The floors are the PROVISIONAL step 2 values.
- Decoy scores were not recomputed.
- The six-genome alias was not applied to the shared alias file or the corrected genome table.
- The `intel` versus ryzen speed difference was not measured on the same chunk.
- The 2,000-genome chunk was not tuned to 1.5 h.
- Why the protein total is 1,642 higher than in the melanin run was not traced.
- Candidate tables (`candidates.chunk000NN.PROVISIONAL.tsv.zst`, 44 MB) are not committed.

## 8. Open decisions for step 5 (owner)

All are PROPOSED. They rest only on the counts above.

1. Add F3547434 / F201F649 to the shared alias file and the corrected genome table.
2. The 23 steps at 90% or more of genomes need placement (with decoys or outgroups in the tree) before any presence or loss claim. A joint tree is suggested for the pairs in section 5 (glutaredoxins; ferric reductase with NADPH oxidase B; the P1B-type copper and cadmium ATPases).
3. Subsampling before trees: `gst_family` 349,003 and `ferric_reductase` 229,497 and `ycf1_abcc` 217,257 proteins are too many for one tree each. A clustering threshold is not chosen.
4. Small steps (`mt_type11_yarrowia`, `mt_cmt_cryptococcus`, `ferritin`, `nrps_coprinoferrin_type`, `phytochelatin_synthase`) have narrow taxonomic spread. Whether this is the true distribution or the effect of the references and the floor is open.
