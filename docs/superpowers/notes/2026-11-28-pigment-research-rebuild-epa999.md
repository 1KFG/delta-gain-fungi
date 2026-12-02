---
title: "Pigment trees: re-search of rewritten genomes, rebuild of three trees, epa-ng 0.999 for all earlier trees"
subtitle: "Branch pathway-census-pigment-replace. PROVISIONAL. Owner decisions of 2026-11-28."
date: 2026-11-28
---

::: {.callout-important}
## Status and limits

- Labels: MEASURED = computed from files named here. UNVERIFIED = not tested. PROPOSED = a choice of mine. All results are PROVISIONAL.
- Nothing under `reports/` or `docs/` (other than this note and its tables) was changed. No push, no merge. `wt_realdata`, `wt_step5b` and `wt_melanin` were read only.
- The three searches use the same HMM files and the same cutoff values as the original searches (section 1). The carotenoid searches used floor values (150, 300), not the rule values (369.3, 1332.5). I kept the floors so that old and new rows are comparable. PROPOSED reading of "same min_score rule values". Tell me if you meant the rule values.
- Bootstrap support exists only for the three rebuilt trees. The old trees have no bootstrap, so a before/after stability comparison is not possible. UNVERIFIED whether the old trees were more stable.
:::

## 1. Re-search of the genomes whose protein file changed (decision 1)

Method (MEASURED, scripts in `analysis/pathway_census/curation_scripts/pigment_v2/`):

- Genomes: all genomes whose protein file has an mtime later than the start of the original search (not only the genomes that had rows). Counts: 58 (ggpp_floor150, start 2026-11-23 10:20:31), 58 (astaxanthin_floor300, 10:21:27), 53 (melanin_myco_full, 2026-11-24 10:26:46). Lists: `2026-11-28-pigment-v2-changed-genomes-*.tsv`.
- Files: current files from `proteins_path` of the searched manifests. The six alias genomes (F8B45790, FE41F6C9, FE750E90, FF465DA3, F6D07108, F3547434) use the alias prefix as the locus tag in the search manifest. Result: 0 bad id prefixes and 0 missing files in both re-searches.
- HMMs: ggpp_synthase and astaxanthin_synthase from `wt_realdata/.../results/hmms/carotenoid`. Their sha256 equal the values recorded in `results/search/carotenoid_5genomes_reannot/hmms_and_scores.sha256` (MEASURED). The 18 melanin and mycosporine HMMs equal `results/search/melanin_myco_full/hmms_all.sha256` (MEASURED, all OK). UNVERIFIED: that the carotenoid HMM files at the time of the original search were the same bytes (no checksum was recorded then; mtime 2026-11-22 11:02, before the search).
- Cutoffs: 150 (ggpp_synthase), 300 (astaxanthin_synthase), and `min_scores.combined.omt100.6.PROVISIONAL.tsv` (18 steps).
- Jobs (partition intel, 2 CPUs, 8 GB): carotenoid 32539058, 48 s, 517,999 proteins, 177 rows. Melanin and mycosporine 32539061, 7 min 41 s, 478,299 proteins, 360 rows. The first submission with 8 CPUs stayed pending on `AssocGrpCpuLimit` and was cancelled.
- Merge (`merge_candidates.py`): old rows whose protein id prefix is the locus tag or alias prefix of a re-searched genome were removed. The new rows were added as chunk 6. Merged folders: `results/search/ggpp_floor150_v2`, `astaxanthin_floor300_v2`, `melanin_myco_full_v2` (not in git).
- Check after the pipeline: 0 of 23,376 protein files have an mtime later than 2026-11-28 08:28:00 (re-search of the carotenoid set began 08:27:39; a 21 s gap is not covered). MEASURED (`recheck_changed_after_research.tsv`: header only).

Candidate rows before and after (MEASURED, `2026-11-28-pigment-v2-merge-report-*.tsv`):

| Tree | Step | Rows before | Dropped (old rows of re-searched genomes) | New rows of those genomes | Rows after |
|---|---|---|---|---|---|
| ggpp_synthase | ggpp_synthase | 52,479 | 103 | 103 | 52,479 |
| astaxanthin_synthase | astaxanthin_synthase | 4,459 | 74 | 74 | 4,459 |
| hppd_v2 | hppd | 20,103 | 28 | 28 | 20,103 |
| tyrosinase_v2 | tyrosinase | 50,452 | 126 | 126 | 50,452 |
| ddgs | ddgs | 8,866 | 14 | 14 | 8,866 |
| omt_v2 | omt | 14,441 | 11 | 11 | 14,441 |
| ayg1 | ayg1 | 11,836 | 25 | 25 | 11,836 |

The row count does not change in any tree. The rows themselves change: for the re-searched genomes, only 10 of 103 (ggpp), 19 of 74 (astaxanthin), 2 of 28 (hppd), 10 of 126 (tyrosinase), 1 of 14 (ddgs), 1 of 11 (omt) and 1 of 25 (ayg1) protein ids occur in both old and new rows, and none of these has the same score and coordinates (MEASURED). The rewritten annotations renumbered the proteins. Other steps of `melanin_myco_full` also keep their row counts (report file).

Extraction (MEASURED, `extract_v2.sbatch`, `--searched` and `--alias`, no `--newer-than`, no seqdb read): 0 failures and 0 seqdb fallback genomes in all 7 trees. Domains: 52,479 / 4,459 / 20,103 / 50,452 / 8,866 / 14,441 / 11,836. Against the extraction of 2026-11-27, the sequences of ids present in both are equal (0 differences) in 6 trees; astaxanthin_synthase has 19 ids with a different sequence (table `2026-11-28-pigment-v2-extraction.tsv`; the column `rows_before` of astaxanthin_synthase there is 12 because the old `candidates_step.tsv` has 12 lines; its `extract_summary.json` says 4,459 rows; cause UNVERIFIED). The other differences are ids that exist only in the old or only in the new set (the renumbering above): ggpp 93, astaxanthin 55, hppd 26, tyrosinase 116, ddgs 13, omt 10, ayg1 24.

Placement of the new domains on the OLD trees (epa-ng 0.999/10000; MEASURED, `2026-11-28-pigment-v2-before-after-A.tsv` = original run to this run, `-B.tsv` = 2026-11-27 run to this run):

| Tree | Target rows (original / 11-27 / now) | Genomes with a target protein (original / 11-27 / now) | Label changes original to now | Genomes lost / gained (original to now) |
|---|---|---|---|---|
| ggpp_synthase | 31,243 / 31,296 / 31,296 | 21,933 / 21,958 / 21,958 | 50 | 0 / 25 |
| astaxanthin_synthase | 0 / 0 / 0 | 0 / 0 / 0 | 0 | 0 / 0 |
| hppd_v2 | 20,083 / 20,102 / 20,102 | 16,830 / 16,846 / 16,846 | 14 | 0 / 16 |
| tyrosinase_v2 | 50,433 / 50,452 / 50,452 | 14,216 / 14,220 / 14,220 | 14 | 0 / 14,220AIN |
| ddgs | 8,864 / 8,866 / 8,866 | 8,760 / 8,762 / 8,762 | 1 | 0 / 2 |
| omt_v2 | 11,730 / 11,733 / 11,733 | 10,446 / 10,449 / 10,449 | 2 | 0 / 3 |
| ayg1 | 11,835 / 11,836 / 11,836 | 8,525 / 8,526 / 8,526 | 0 | 0 / 1 |

Reading: the re-search gives the same placement counts as the seqdb fallback of 2026-11-27 (0 label differences between the 11-27 run and this run in all 7 trees of `-B.tsv`). So the `--newer-than` rule of 2026-11-27 gave the same calls on the old trees. UNVERIFIED for the rebuilt trees (not run with the rule).

## 2. Rebuild of ggpp_synthase, ddgs, omt_v2 (decision 2)

Method (MEASURED; `rebuild.sbatch`, same steps as the original runs): the fixed `domains.faa` from section 1 as input; mmseqs2 easy-cluster (`-c 0.8`, cov-mode 0; identity 0.5 for ggpp_synthase, 0.8 for ddgs, 0.7 for omt_v2, as in the original run logs); stratified representatives (cap 300, seed 1); `make-refset` with the same reference, decoy, named-member and outgroup files as the original runs; mafft --auto; clipkit smart-gap; raxml-ng LG+G4, `pars{2}`, seed 1; clade rule as in the original run (ggpp_synthase: smallest side, rooted on decoys; ddgs, omt_v2: largest side, 6 `tree_outgroup` leaves). Bootstrap: 50 NNI replicates (10 tasks of 5, `--bootstrap --opt-topology nni`, seeds 1001 to 1010). The ddgs and omt_v2 trees keep their 6 outgroup leaves, as the originals had; no outgroup was added or removed, ML trees are unrooted. If "no outgroup" meant dropping them, the ddgs and omt_v2 trees must be rebuilt. The old trees are kept (`results/step5/pigment_replace/<tree>/`, not changed).

Folders (not in git): `results/step5/pigment_v2/<tree>/newtree/` (tree, clade files, bootstrap) and `newtree_place/` (placement). Jobs: rebuild 32539387 (ggpp, 1 h 36 min), 32539390 (ddgs, 7 min), 32539393 (omt_v2, 25 min); bootstrap tasks 1 CPU each (ggpp 12 to 15 min per task of 5, ddgs 1 min, omt_v2 2 to 4 min); placement on the new tree 31 min, 2 min 44 s, 3 min 45 s.

Check of the leaves (MEASURED): the non-representative leaves (references, decoys, outgroups, named members) of the new `ref_set.faa` are the same ids as in the old one in all three trees. Only representatives differ: 3 representatives of ddgs (F2DC5960_008676-T1, F4132733_002484-T1, FADCCC61_005544-T1) were in the old tree and are not in the new one.

| Item | ggpp_synthase old / new | ddgs old / new | omt_v2 old / new |
|---|---|---|---|
| Clusters (identity as above) | 509 / 474 | 131 / 128 | 420 / 413 |
| Leaves | 375 / 375 | 156 / 153 | 311 / 311 |
| Leaves in both trees | 209 | 153 | 196 |
| Trimmed columns | 1,696 / 1,588 | 716 / 611 | 626 / 614 |
| Final log-likelihood (new) | -177,787.5 | -61,425.8 | -99,898.6 |
| Target size in leaves | 190 / 339 | 133 / 131 | 134 / 159 |
| Reference, named-member, decoy, outgroup leaves that change clade label | 32 of 75 | 0 of 25 | 0 of 11 |
| NNI trees (of 50) that have a target | 50 | 50 | 50 |
| NNI trees whose target equals the target of the best tree | 0 | 50 | 0 |
| Jaccard of the NNI target to the best-tree target (median / minimum) | 0.47 / 0.19 | 1.00 / 1.00 | 0.09 / 0.02 |

Boundary changes (MEASURED, `2026-11-28-pigment-v2-boundary-*.json`):

- **ddgs: the target boundary did not move.** No labelled leaf changes clade (0 of 25 anchors). The 3 references are in the target. The target has 131 leaves (133 before) because 3 old representatives are not in the new tree (156 to 153 leaves). The target equals the best-tree target in all 50 NNI trees.
- **ggpp_synthase: the target boundary moved.** The target grows from 190 to 339 leaves. Named members outside the target: 29 before, 3 now. 29 named members moved into the target and 3 moved out (A0A1U8QLG8, B2DBE9, Q6F5E6), which gives the 32 label changes of the table (target holds 34 named members before, 60 now). Decoy-side leaves: 156 before, 33 now. The 2 references are in the target in both trees. In placement: target rows 31,296 (old tree, new domains) to 51,393 (98.0% of 52,479 rows); decoy rows 15,430 to 881; unassigned 5,753 to 205. Label changes: decoy to target 15,421, unassigned to target 5,753, target to decoy 872, target to unassigned 205 (`-D`). Genomes with a target protein: 21,958 to 22,089 (13 lost, 144 gained). The 13 lost genomes have all their ggpp rows in the decoy clade now: F096CFDF, F2E7B2A9, F44C6756, F4D17C71, F62F8FAB, F82DC78C, F866FB1A, FB142879, FB6ACE43, FE8C7AE4, FF174881, FF66F99A, FFD57DD5.
- **omt_v2: the target boundary moved.** Target 134 to 159 leaves; 0 labelled anchors change; 7 shared leaves change label (all representatives). Target rows 11,733 to 12,883; decoy 2,702 to 1,552 (1 row to outgroup). Label changes 1,157: decoy to target 1,145, unassigned to target 5, decoy to unassigned 5, unassigned to decoy 1, decoy to outgroup 1. Genomes with a target protein 10,449 to 10,628 (0 lost, 179 gained).
- Stability: the new ggpp_synthase and omt_v2 targets are not stable under NNI bootstrap. The target of the best tree is not reproduced in any of the 50 trees. The rule picks a different side in the bootstrap trees (the smallest side with both references and no decoy in ggpp_synthase; the largest side free of labelled leaves in omt_v2, where one reference and few labelled leaves make the choice sensitive). MEASURED. The old trees have no bootstrap, so UNVERIFIED whether this instability is new. The 24 wrong leaves of the earlier note (21 ggpp_synthase, 1 ddgs, 2 omt_v2) were predicted to sit in the target; in ggpp_synthase the target did grow. UNVERIFIED whether the larger targets are more correct. Do not read the 51,393 rows as a better call without a check of the decoy leaves that now sit outside the target.

Placement summary per step, original run to rebuilt tree (MEASURED, `-C.tsv`): ggpp_synthase labels decoy=15444, target=31243, unassigned=5787 to decoy=881, target=51393, unassigned=205 (genomes with target 21,933 to 22,089; 13 lost, 169 gained); ddgs target=8,864 (decoy 1) to target=8,866 (genomes 8,760 to 8,762); omt_v2 decoy=2703, target=11730, unassigned=6 to decoy=1552, outgroup=1, target=12883, unassigned=5 (genomes 10,446 to 10,628; 0 lost, 182 gained). `-D.tsv` compares the old tree with the new tree on the same new domains.

Not rebuilt (as instructed): astaxanthin_synthase, hppd_v2, tyrosinase_v2, ayg1. Their leaf check of 2026-11-27 stays: 95 differing leaves in 7 trees, 71 of them stay in the clade of their leaf (not rebuilt, so the effect of those leaves is UNVERIFIED).

## 3. epa-ng `--filter-acc-lwr 0.999 --filter-max 10000` for all earlier trees (decision 3)

Method (MEASURED): `epa999.sbatch` copies the tree, model, trimmed alignment, clade file, old domains and old candidate rows of the old run folder and repeats hmmalign, epa-ng, `upo_place assign` (`--min-lwr 0.5 --max-pendant 1.0`) and `assign_steps` (`--min-support 0.5`). No tree was rebuilt and no domain was changed. Results: `results/step5/epa999/<pathway>/<tree>/` (not in git). Only the new epa-ng settings differ from the old runs.

Check of the method (MEASURED, 2 trees): with the OLD epa-ng default (`--filter-acc-lwr 0.99 --filter-max 7`) the same script reproduces the stored `assign.tsv` of `tsp2` and `laccase_diphenol`: clade, support and best clade of every query are identical (rows sorted; the row order differs).

Coverage: 42 trees with a placement run. 33 were run now (2 CPUs each, all COMPLETED). 9 come from runs with the same settings that already existed: `hppd` and `tyrosinase` (the `_allplace` folders of the melanin-myco branch) and the 7 pigment trees (the `_ctrl` runs of 2026-11-27, old domains). The two joint PKS trees (0.7 and 0.8, `_allplace` runs of 2026-11-25) are not repeated; `epa_cap_survey.tsv` shows identical counts for default and all-placements in all 6 PKS step calls (e.g. thn_synthase target 3,163, unassigned 446 at 0.7). Not included (no placement run in the old folder, so nothing to restate): lycopene_cyclase (v1), scytalone_dehydratase v1 and `_id50` and `_with_cfoI_stopped`, omt (v1), sdr_joint; and the folders `tyrosinase_par`, `laccase_diphenol_v2_epafilter`, `*_allplace` (copies). The carotenoid trees `carx`, `crtr`, `ylo1` have no tree folder (none found).

Result (MEASURED, `2026-11-28-epa999-summary-all.tsv` has all 42 rows): **35 of 42 trees have identical target rows, unassigned rows and genome counts. 7 trees change; 0 genomes are lost in any tree.**

| Tree | Step | Rows | Target rows before / after | Unassigned before / after | Genomes with target before / after | Label changes |
|---|---|---|---|---|---|---|
| acaa | acaa | 2,358 | 495 / 495 | 189 / 188 | 284 / 284 | 1 (unassigned to decoy) |
| ggpp_synthase | ggpp_synthase | 52,474 | 31,243 / 31,260 | 5,787 / 5,762 | 21,933 / 21,943 | 25 |
| hppd | hppd | 20,098 | 5,850 / 5,850 | 32 / 14 | 5,685 / 5,685 | 18 (unassigned to decoy) |
| hppd_v2 | hppd | 20,098 | 20,083 / 20,097 | 14 / 0 | 16,830 / 16,842 | 14 |
| tyrosinase | tyrosinase | 50,447 | 50,426 / 50,446 | 21 / 1 | 14,212 / 14,219 | 20 |
| tyrosinase_v2 | tyrosinase | 50,447 | 50,433 / 50,447 | 14 / 0 | 14,216 / 14,219 | 14 |
| laccase_diphenol_v2 | laccase_diphenol | 402 | 198 / 402 | 204 / 0 | 135 / 215 | 204 (unassigned to target) |

All other 35 trees (carotenoid: astaxanthin_synthase, acaa_best, cars, cars_v2, cars_v2best, cart, cart_alldomains, lycopene_cyclase_v2, phytoene_desaturase, phytoene_synthase, phytoene_synthase_v2, tdh, tdh_id80, tsp2, tsp3, tsp3_v2; melanin and mycosporine: ayg1, ayg1_id50, laccase_abr2, laccase_abr2_id50, mco_abr1, mco_abr1_id50, scytalone_dehydratase_v2, t3hn_reductase, t4hn_reductase, asp_melanin_tyrosinase, asp_melanin_tyrosinase_id50, aspulvinone_e_synthase, aspulvinone_e_synthase_id50, hmga, laccase_diphenol, laccase_diphenol_id50, ddgs, ddgs_id50, omt_v2): every count in the table above is equal before and after. The `laccase_diphenol_v2` change is the known cap artefact (all 204 unassigned queries were cap hits in the survey of 2026-11-25). The number of queries with 7 or more placements rises, as expected, because the cap of 7 is gone (column `ncap7_*` in the summary).

### Draft: numbers to restate on the carotenoid page (NOT applied; no live page or `reports/` file was edited)

UNVERIFIED: I did not read the live page, so I do not know which numbers it states. These are the carotenoid numbers that change from the epa-ng setting alone:

- ggpp_synthase, proteins in the target: 31,243 to 31,260 (+17). Genomes with a ggpp_synthase protein in the target: 21,933 to 21,943 (+10). Labels: decoy 15,444 to 15,452, unassigned 5,787 to 5,762.
- acaa: 1 query changes from unassigned to decoy. Target rows and genomes (495, 284) do not change.
- No change in astaxanthin_synthase, acaa_best, cars (all three versions), cart (both), lycopene_cyclase_v2, phytoene_desaturase, phytoene_synthase (both), tdh (both), tsp2, tsp3 (both).
- If the page uses the rebuilt ggpp_synthase tree (section 2), the numbers are different again: target rows 51,393, genomes 22,089. That needs your decision first (section 2, stability).

## 4. Failures and open points

- Job 32539383 (tyrosinase_v2 placement on the old tree) ran out of memory at 6 GB in epa-ng (MaxRSS 6.3 GB at 1 h 19 min). Re-run as job 32542400 with 12 GB and 2 CPUs: COMPLETED, 46 min 46 s.
- Waiting time: jobs sat on `AssocGrpCpuLimit` because the group held about 1,100 CPUs. Jobs with 2 CPUs started; jobs with 8 CPUs did not. All runs used 2 to 4 CPUs.
- The rebuilt ggpp_synthase and omt_v2 trees give target boundaries that move and are not stable under NNI bootstrap (section 2). I did not change the clade rule.
- Alias genomes: the ids of the 6 alias genomes carry the new prefix in the new rows; the genome call uses `prefix_aliases.tsv` (as in 2026-11-27).
- Not done: stability of the old trees (no bootstrap exists), identification of the old protein files that the original search read, a check of the decoy leaves of the rebuilt ggpp_synthase tree, re-placement of the rebuilt trees with other cutoffs, and any edit of reports.

## 5. Files

- Scripts: `analysis/pathway_census/curation_scripts/pigment_v2/` (`research_manifest.py`, `submit_research.sh` (copy in results folder), `merge_candidates.py`, `extract_v2.sbatch`, `rebuild.sbatch`, `epa999.sbatch`, `epa999_array.sbatch`, `epa999_trees.sh`, `chain.sh`, `finalize.sh`, `epa_compare.py`, `extract_diff.py`, `boundary.py`, `stability_single.py`), and `curation_scripts/pigment_replace/find_changed.py`.
- Tables next to this note: `2026-11-28-pigment-v2-*`, `2026-11-28-epa999-*`.
