# Pigment steps: term (c) of the stability rule (exclusivity)

Date: 2026-11-29. Status: PROVISIONAL. No report, figure or label file was changed.
Tables and script: `2026-11-29-pigment-exclusivity-check/` (next to this note).

## 1. Definition used, and where it comes from

The DNA repair labels compute exclusivity in `analysis/pathway_census/curation_scripts/dna_repair_placement/dr_exclusive.py` (worktree `wt_dnarepair`). Output: `results/step5/dna_repair_v3/step_exclusive.PROVISIONAL.tsv`.

- Proteins in target of step S: proteins whose `our_clade` is `target` in the placement file of S. These are the `assigned` rows of `assigned.PROVISIONAL.tsv`.
- Exclusive protein: a protein in the target of S that is not `target` for any other step of the comparison set.
- Exclusive share = exclusive proteins / proteins in target of S.
- Comparison set in DNA repair: the steps that share one tree (`trees.tsv`).

I used the same definition. For the pigment steps I checked that the `assigned` count equals the `our_clade == target` count of `assign.tsv` for 24 of 27 steps. The three PKS steps differ (3,171 vs 3,163; 616 vs 609; 2,126 vs 2,123). The cause was not checked. I used the `assigned` rows because the heatmaps and gain/loss runs use them.

Comparison sets (the owner asked for the first two; the other two are extra):

1. Within the pathway set: carotenoid (10 steps), melanin DHN (9), L-DOPA (6), mycosporine (2).
2. All pigment steps together (27 steps).
3. DHN plus L-DOPA together (15 steps).
4. The three PKS steps on their joint tree (the DNA repair definition applied literally: one tree).

## 2. Files used per step

All files are `assigned.PROVISIONAL.tsv` (full list with protein counts: `inputs.real.tsv`).

- Carotenoid: `wt_realdata/.../results/step5/carotenoid/<step>/`. These are the ten files named in the carotenoid report for figures 7 and 8 (`phytoene_synthase_v2`, `lycopene_cyclase_v2`, `phytoene_desaturase`, `cart`, `cars_v2`, `tsp3_v2`, `acaa`, `tsp2`, `tdh_id80`, `ggpp_synthase`).
- Melanin DHN PKS steps: `wt_melanin/.../melanin_dhn/pks_joint_id0.8/assigned.<step>.PROVISIONAL.tsv`.
- Other melanin and mycosporine steps: `wt_step5b/.../results/step5/...`, as listed in `reports/melanin/bin/steps.tsv` and `reports/mycosporine/bin/make_myco_calls.sh` (`scytalone_dehydratase_v2_allplace`, `tyrosinase_v2_allplace`, `laccase_diphenol_v2_allplace`, `hppd_v2`, `ddgs_allplace`, `omt_v2`).
- Check on the epa999 files of `wt_pigment` (carotenoid): only `ggpp_synthase` differs (31,260 against 31,243 proteins). All exclusive shares are the same (`excl_*.epa999.tsv`). I did not rerun the non-carotenoid steps on epa999 files.
- `atp_grasp_ligase` is not placed (report), so it has no row.

## 3. Result

Shares are exclusive proteins / proteins in target. "Set" and "all pigment" shares are equal for every step: no protein of one pathway set is in the target of a step of another set. (MEASURED, `excl_within_set.real.tsv`, `excl_all_pigment.real.tsv`.)

| step | proteins in target | in target of another step | exclusive share (set) | exclusive share (all pigment) | most overlapped steps | (a) target / tree leaves | (b) best target in bootstrap | (c) at least 0.5 | label now | label change under (c) |
|---|---:|---:|---:|---:|---|---|---|---|---|---|
| ggpp_synthase | 31,243 | 0 | 1.000 | 1.000 | none | 190/375 = 0.507 | 0/100 old; 0/50 rebuilt; 0/100 larger | yes | family present (owner) | no |
| phytoene_synthase_v2 | 10,815 | 9,389 | 0.132 | 0.132 | lycopene_cyclase_v2 9,372; phytoene_desaturase 198 | 185/220 = 0.841 | not run | no | target | **yes** |
| phytoene_desaturase | 9,760 | 198 | 0.980 | 0.980 | phytoene_synthase_v2 198; lycopene_cyclase_v2 181 | 7/15 = 0.467 | not run | yes | target | no |
| lycopene_cyclase_v2 | 9,492 | 9,372 | 0.013 | 0.013 | phytoene_synthase_v2 9,372; phytoene_desaturase 181 | 52/66 = 0.788 | not run | no | target | **yes** |
| cart | 5,303 | 0 | 1.000 | 1.000 | none | 22/27 = 0.815 | not run | yes | target | no |
| cars_v2 | 331 | 319 | 0.036 | 0.036 | tsp3_v2 319 | 13/131 = 0.099 | not run | no | target | **yes** |
| tsp3_v2 | 319 | 319 | 0.000 | 0.000 | cars_v2 319 | 10/116 = 0.086 | not run | no | target | **yes** |
| acaa | 495 | 0 | 1.000 | 1.000 | none | 37/105 = 0.352 | not run | yes | target | no |
| tsp2 | 829 | 0 | 1.000 | 1.000 | none | 9/64 = 0.141 | not run | yes | target | no |
| tdh_id80 | 882 | 0 | 1.000 | 1.000 | none | 75/266 = 0.282 | not run | yes | target | no |
| thn_synthase | 3,163 | 0 | 1.000 | 1.000 | none | 240/559 = 0.429 | 88/100 | yes | target | no |
| hexaketide_pks | 609 | 1 | 0.998 | 0.998 | ayg1 1 | 56/559 = 0.100 | 99/100 | yes | target | no |
| heptaketide_pks | 2,123 | 0 | 1.000 | 1.000 | none | 22/559 = 0.039 | 81/100 | yes | target | no |
| ayg1 | 11,835 | 2 | 1.000 | 1.000 | t4hn_reductase 1; hexaketide_pks 1 | 267/283 = **0.943** | not run | yes | target | no (fails (a)) |
| t4hn_reductase | 8,457 | 1 | 1.000 | 1.000 | ayg1 1 | 192/281 = 0.683 | not run | yes | target | no |
| t3hn_reductase | 2,236 | 0 | 1.000 | 1.000 | none | 5/281 = 0.018 | not run | yes | target | no |
| scytalone_dehydratase_v2_allplace | 8,050 | 0 | 1.000 | 1.000 | none | 167/218 = 0.766 | not run | yes | target | no |
| laccase_abr2 | 3,809 | 4 | 0.999 | 0.999 | mco_abr1 4 | 82/267 = 0.307 | not run | yes | target | no |
| mco_abr1 | 1,918 | 4 | 0.998 | 0.998 | laccase_abr2 4 | 106/124 = 0.855 | not run | yes | target | no |
| tyrosinase_v2_allplace | 50,447 | 0 | 1.000 | 1.000 | none | 1007/1010 = **0.997** | not run | yes | target | no (fails (a)) |
| laccase_diphenol_v2_allplace | 402 | 0 | 1.000 | 1.000 | none | 70/87 = 0.805 | not run | yes | target | no |
| hppd_v2 | 20,083 | 0 | 1.000 | 1.000 | none | 662/667 = **0.993** | not run | yes | family present (report role) | no |
| hmga | 2,313 | 0 | 1.000 | 1.000 | none | 75/76 = **0.987** | not run | yes | family present (report role) | no |
| aspulvinone_e_synthase | 83 | 0 | 1.000 | 1.000 | none | 18/55 = 0.327 | not run | yes | target | no |
| asp_melanin_tyrosinase | 42 | 0 | 1.000 | 1.000 | none | 5/112 = 0.045 | not run | yes | target | no |
| ddgs_allplace | 8,864 | 0 | 1.000 | 1.000 | none | 133/156 = 0.853 | 50/50 (rebuilt tree) | yes | target | no |
| omt_v2 | 11,730 | 0 | 1.000 | 1.000 | none | 134/311 = 0.431 | 1/100 old; 0/50 rebuilt; 29/100 larger | yes | family present (owner) | no |

Machine-readable: `pigment_term_c_summary.tsv`. Per-comparison tables: `excl_within_set.real.tsv`, `excl_all_pigment.real.tsv`, `excl_melanin_dhn_plus_ldopa.real.tsv`, `excl_pks_joint_tree.real.tsv` (and `.epa999` for the carotenoid check).

Steps that change from target to family present under term (c): `phytoene_synthase_v2`, `lycopene_cyclase_v2`, `cars_v2`, `tsp3_v2`. That is 4 of the 23 steps that are labelled target now. No other step changes under (c).

Sources of the other terms:

- (a): `target_size / n_leaves` from `clade_report.json` in each step folder. `n_leaves` is the leaf count of the whole tree file. For the PKS steps (a) is from the PKS note (`wt_melanin`, `2026-11-29-pks-ks-tree-results.md`, full-length tree). I did not check that DNA repair uses the same leaf count (UNVERIFIED).
- (b): bootstrap counts exist only for `ggpp_synthase`, `omt_v2` and `ddgs` (`wt_pigment` notes and reports) and the three PKS steps (`wt_melanin` PKS note and `bootstrap_report/stability_per-step.tsv`, 100 NNI trees, full-length tree). For every other step no bootstrap run was found. Term (b) is UNVERIFIED for them.

## 4. Reading traps

1. **Overlap in the carotenoid result is two domains in one protein.** For the 9,372 proteins in the target of both `phytoene_synthase_v2` and `lycopene_cyclase_v2`, the aligned domain regions are disjoint in 9,368 (MEASURED, `domain_coords.tsv` of the two steps). Each step is cut at its own domain. The pipeline `fusion_candidate` column is False for all rows of these two steps, so the flag did not mark them. These proteins have the two-domain architecture that one would expect of a bifunctional enzyme. That reading is not tested here (no activity data). Under the rule as written they still count as not exclusive.
2. **`cars_v2` and `tsp3_v2` are one protein set by decision.** Owner decision 4 of 2026-11-23: two steps, one protein set. The 319 shared proteins are 96% of `cars_v2` and 100% of `tsp3_v2`. Exclusivity cannot pass for them by design.
3. **The PKS note and this note use two definitions.** The PKS note (`2026-11-29-pks-ks-tree-results.md`) gives exclusive shares of 0.035 to 0.076. It counts a protein as exclusive when it hit only one PKS HMM in the search (`n_steps_hit` equal to 1). The DNA repair definition counts targets of other steps on the tree. On the joint tree the three PKS targets do not overlap (0 shared proteins for every pair; MEASURED, `excl_pks_joint_tree.real.tsv`), so the DNA repair definition gives 1.000, 1.000 and 1.000. The two definitions give opposite labels for the PKS steps. This is an owner decision (section 5).
4. **Exclusive share is a within-run property of the placement.** Most of the 27 steps have shares of 0.98 to 1.000 because the steps are different protein families. A high share here does not show that the step is correct.
5. **Term (a) fails for four steps that currently count.** `ayg1` (0.943), `tyrosinase_v2_allplace` (0.997), `hppd_v2` (0.993) and `hmga` (0.987) hold more than 90% of the tree leaves. `hppd_v2` and `hmga` are already read as family present in the melanin report. This is outside the question asked, but it is the same rule. The leaf-count basis is UNVERIFIED (section 3).

## 5. Decisions for the owner

1. Apply term (c) as measured to the four carotenoid steps? Options: relabel `phytoene_synthase_v2`, `lycopene_cyclase_v2`, `cars_v2` and `tsp3_v2` as family present; or treat the two-domain proteins as an exception (PS/LC pair) and `cars`/`tsp3` as one step.
2. If the cars/tsp3 set is merged into one step, exclusivity is computed against the other steps only. This was not computed here. The result would be 1.000 for the merged set because neither step overlaps any other step (MEASURED: both have 0 overlap outside the pair).
3. Which exclusivity definition applies to the PKS steps: the tree-target definition of DNA repair (all three pass (c)) or the HMM-hit definition of the PKS note (all three fail). The PKS steps would still need term (b) from the KS or full-length tree (88, 99, 81 of 100 on the full-length tree: pass; 53, 70, 40 on the KS tree: fail).
4. Whether term (a) applies to `ayg1` and `tyrosinase_v2_allplace` (0.943 and 0.997 of leaves).
5. Whether bootstrap runs (term (b)) are wanted for the 21 steps without one. Not run here.

## 6. Not done here

- No bootstrap, no placement, no change to any report, heatmap, gain/loss run or label file.
- Non-carotenoid steps were not recomputed on the epa999 files.
- The cause of the 3 to 8 row differences between `assigned` and `our_clade == target` for the PKS steps was not checked.
- The 21 steps with no stored (b) value stay UNVERIFIED for term (b).
- Python run with `/usr/bin/python3.12 -I`; the script reads only. No SLURM job was used (runtime in seconds on the login node).
