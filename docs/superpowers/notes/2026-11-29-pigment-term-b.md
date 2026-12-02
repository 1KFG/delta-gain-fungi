---
title: "Pigment steps: term (b) of the stability rule on the stored trees"
subtitle: "Branch pathway-census-pigment-term-b. PROVISIONAL. Owner decision of 2026-11-29."
date: 2026-11-30
---

::: {.callout-important}
## Status and limits

- MEASURED = computed from files named here. UNVERIFIED = not tested. All results are PROVISIONAL.
- No push, no merge, no deletion in `/bigdata/stajichlab/shared`. No report, figure, label file or original step folder was changed. The stored alignments, trees and models were copied, not edited.
- Term (b) here means: the target leaf set of the best tree is found **exactly** (same leaf set) in the bootstrap tree. A tree with a near-equal target counts as a miss. The median Jaccard is reported next to it to show how near the misses are.
- The bootstrap uses 100 NNI replicates on the stored alignment (`raxml-ng 2.0.4 --bootstrap --opt-topology nni`, LG+G4). It does not rebuild any tree. Replicates start from the same alignment with different seeds. The result tests the search, not the choice of representatives.
- The threshold of term (a) (target share of leaves, 0.90 or less) is the reading of the note of 2026-11-28 (PROPOSED there). I did not find the owner's exact wording (UNVERIFIED).
- Hppd_v2 and hmga were skipped (owner). The PKS steps were not run again (owner exception: they stay target on the full-length tree; 88, 99, 81 of 100 from the PKS note).
:::

## 1. Method

- Inputs: for each step, `ref_set.trim.afa`, `ref.raxml.bestTree`, `ref.raxml.bestModel`, `clade_members.tsv` and `clade_report.json` from the step folder of `wt_realdata` (carotenoid), `wt_step5b` (melanin, mycosporine). Source paths: `curation_scripts/pigment_term_b/steps.tsv`. The `_allplace` folders hold the same tree, alignment and clade file as the folder without the suffix (md5 equal, checked for scytalone_dehydratase_v2, tyrosinase_v2, laccase_diphenol_v2, ddgs).
- `t3hn_reductase` and `t4hn_reductase` share one tree and one alignment (md5 equal). One bootstrap set serves both. Their target rules differ.
- Target rule per tree. Roles come from `clade_members.tsv`. The rule that reproduces the stored best-tree target exactly was used: `smallest` (smallest side with all references and no decoy or outgroup) or `largest_free` (largest side with all references and no decoy, outgroup or named member). In all 20 steps one of the two rules reproduced the stored target. Outgroups are passed to the rule (as `ks_stability.py` does). The tree is unrooted; the rule uses bipartitions.
- Term (b) = trees whose target equals the best-tree target / 100. A tree with no target counts as a miss. Median Jaccard is over trees that have a target. Median with a missing target counted as 0 is in `term_b_table.tsv` (it differs from the first only for `t4hn_reductase`: 0.946 against 0.0, because only 48 trees have a target, and for `phytoene_synthase_v2`: 0.997 against 0.962).
- Term (c) is the exclusive share of the note `2026-11-29-pigment-exclusivity-check.md` (column all pigment steps; proteins in the target of the step not in the target of another step). It was not recomputed. The copy of its table is `results/step5/pigment_term_b/pigment_term_c_summary.tsv`.
- Label by rule: target if (a) 0.90 or less, (b) 0.80 or more and (c) 0.50 or more; else family present. Owner exceptions: `phytoene_synthase_v2`, `lycopene_cyclase_v2`, `cars_v2`, `tsp3_v2` keep target regardless of (c). They still have to pass (a) and (b).
- Scripts: `analysis/pathway_census/curation_scripts/pigment_term_b/` (`setup_inputs.sh`, `bs.sbatch`, `submit.sh`, `term_b.py`, `run_term_b.sh`, `make_table.py`). Python 3.12 (`/usr/bin/python3.12 -I`).

## 2. Result (MEASURED)

| step | leaves | target leaves | (a) share | trees with target | (b) exact target of 100 | median Jaccard | (c) exclusive share | terms failed | label by rule | label with owner exceptions | label before |
|---|---:|---:|---:|---:|---:|---:|---:|---|---|---|---|
| phytoene_synthase_v2 | 220 | 185 | 0.841 | 74 | 37 | 0.997 | 0.132 | (b) (c) | family present | family present | target |
| phytoene_desaturase | 15 | 7 | 0.467 | 99 | 66 | 1.000 | 0.980 | (b) | family present | family present | target |
| lycopene_cyclase_v2 | 66 | 52 | 0.788 | 100 | 14 | 0.885 | 0.013 | (b) (c) | family present | family present | target |
| cart | 27 | 22 | 0.815 | 100 | 54 | 1.000 | 1.000 | (b) | family present | family present | target |
| cars_v2 | 131 | 13 | 0.099 | 100 | 25 | 0.923 | 0.036 | (b) (c) | family present | family present | target |
| tsp3_v2 | 116 | 10 | 0.086 | 100 | 19 | 0.833 | 0.000 | (b) (c) | family present | family present | target |
| acaa | 105 | 37 | 0.352 | 100 | 87 | 1.000 | 1.000 | none | target | target | target |
| tsp2 | 64 | 9 | 0.141 | 100 | 7 | 0.692 | 1.000 | (b) | family present | family present | target |
| tdh_id80 | 266 | 75 | 0.282 | 100 | 44 | 0.962 | 1.000 | (b) | family present | family present | target |
| ayg1 | 283 | 267 | 0.944 | 91 | 91 | 1.000 | 1.000 | (a) | family present | family present | target |
| t4hn_reductase | 281 | 192 | 0.683 | 48 | 8 | 0.946 | 1.000 | (b) | family present | family present | target |
| t3hn_reductase | 281 | 5 | 0.018 | 100 | 56 | 1.000 | 1.000 | (b) | family present | family present | target |
| scytalone_dehydratase_v2_allplace | 218 | 167 | 0.766 | 95 | 23 | 0.964 | 1.000 | (b) | family present | family present | target |
| laccase_abr2 | 267 | 82 | 0.307 | 100 | 29 | 0.317 | 0.999 | (b) | family present | family present | target |
| mco_abr1 | 124 | 106 | 0.855 | 100 | 98 | 1.000 | 0.998 | none | target | target | target |
| tyrosinase_v2_allplace | 1010 | 1007 | 0.997 | 100 | 100 | 1.000 | 1.000 | (a) | family present | family present | target |
| laccase_diphenol_v2_allplace | 87 | 70 | 0.805 | 100 | 74 | 1.000 | 1.000 | (b) | family present | family present | target |
| aspulvinone_e_synthase | 55 | 18 | 0.327 | 100 | 14 | 0.889 | 1.000 | (b) | family present | family present | target |
| asp_melanin_tyrosinase | 112 | 5 | 0.045 | 100 | 73 | 1.000 | 1.000 | (b) | family present | family present | target |
| ddgs_stored | 156 | 133 | 0.853 | 98 | 3 | 0.985 | 1.000 | (b) | family present | family present | target |

Notes on the table:

- All 20 rows have 100 bootstrap trees. "Trees with target" is the number of the 100 trees in which the rule finds a target.
- `ddgs_stored` is the old stored ddgs tree (156 leaves, target 133). The rebuilt ddgs tree of the earlier note had the best-tree target in 50 of 50 NNI trees (131-leaf target; `2026-11-28-pigment-research-rebuild-epa999.md`). The stored tree has it in 3 of 100. Why the two differ is UNVERIFIED.
- `omt_v2` (1/100 old, 0/50 rebuilt, 29/100 larger) and `ggpp_synthase` were done before and are not repeated.

## 3. Label changes

Before this note, 20 of the steps above were labelled target (column "label before"). Under the rule with the owner exceptions:

- **Stay target (2):** `acaa` (b 87 of 100), `mco_abr1` (b 98 of 100).
- **Change to family present (18):**
  - Fail (b) only (12): `phytoene_desaturase` (66), `cart` (54), `tsp2` (7), `tdh_id80` (44), `t4hn_reductase` (8), `t3hn_reductase` (56), `scytalone_dehydratase_v2_allplace` (23), `laccase_abr2` (29), `laccase_diphenol_v2_allplace` (74), `aspulvinone_e_synthase` (14), `asp_melanin_tyrosinase` (73), `ddgs_stored` (3). Numbers are trees of 100 with the exact target.
  - The four steps with an owner exception on (c) also fail (b) (4): `phytoene_synthase_v2` (37), `lycopene_cyclase_v2` (14), `cars_v2` (25), `tsp3_v2` (19). Under the rule without the exception they fail (b) and (c).
  - Fail (a) only (2): `ayg1` (target share 0.944; b passes with 91 of 100) and `tyrosinase_v2_allplace` (0.997; b passes with 100 of 100). If term (a) is not applied to these two, they stay target. This is the owner's question 4 of the exclusivity note.

  Total: 12 + 4 + 2 = 18.
- Near the threshold: `laccase_diphenol_v2_allplace` 74, `asp_melanin_tyrosinase` 73, `phytoene_desaturase` 66. The measure counts only an identical leaf set. Their median Jaccard is 1.000, so the misses are small differences of the leaf set. With a Jaccard-based reading of (b) (for example median 0.9 or more), more steps would pass. That reading was not applied (the owner defined (b) as presence of the target). See section 5.
- Low Jaccard (the target moves a lot): `laccase_abr2` (median 0.317), `tsp2` (0.692), `tsp3_v2` (0.833), `lycopene_cyclase_v2` (0.885), `aspulvinone_e_synthase` (0.889). `t4hn_reductase` has a target in only 48 of 100 trees.

## 4. Run time and resources (MEASURED)

Partition intel, 1 CPU and 3 GB per task, `$SCRATCH` for work files, results copied to the worktree, stdout compressed with zstd. Seeds 4000 plus the task number. CPU seconds are the sum of the `bs_*.time` files in each `bootstrap_nni` folder (`results/step5/pigment_term_b/<group>/`).

| tree | leaves x columns | tasks x replicates | CPU seconds for 100 replicates | seconds per replicate |
|---|---|---|---:|---:|
| phytoene_desaturase | 15 x 670 | 1 x 100 | 62 | 0.6 |
| cart | 27 x 742 | 1 x 100 | 186 | 1.9 |
| lycopene_cyclase_v2 | 66 x 357 | 1 x 100 | 317 | 3.2 |
| tsp2 | 64 x 395 | 1 x 100 | 423 | 4.2 |
| laccase_diphenol_v2 | 87 x 658 | 1 x 100 | 428 | 4.3 |
| aspulvinone_e_synthase | 55 x 1037 | 1 x 100 | 487 | 4.9 |
| asp_melanin_tyrosinase | 112 x 477 | 1 x 100 | 654 | 6.5 |
| scytalone_dehydratase_v2 | 218 x 294 | 1 x 100 | 1,129 | 11.3 |
| mco_abr1 | 124 x 949 | 1 x 100 | 1,343 | 13.4 |
| acaa | 105 x 906 | 1 x 100 | 1,421 | 14.2 |
| ddgs_stored | 156 x 716 | 1 x 100 | 1,577 | 15.8 |
| t3hn/t4hn (one tree) | 281 x 424 | 1 x 100 | 1,786 | 17.9 |
| tdh_id80 | 266 x 421 | 1 x 100 | 1,805 | 18.1 |
| tsp3_v2 | 116 x 940 | 1 x 100 | 1,822 | 18.2 |
| cars_v2 | 131 x 967 | 1 x 100 | 2,308 | 23.1 |
| laccase_abr2 | 267 x 958 | 2 x 50 | 3,955 | 39.6 |
| ayg1 | 283 x 885 | 2 x 50 | 4,245 | 42.5 |
| phytoene_synthase_v2 | 220 x 1095 | 2 x 50 | 4,527 | 45.3 |
| tyrosinase_v2 | 1010 x 3839 | 50 x 2 | 139,056 | 1,390.6 |

- Replicate time rises with leaves x columns. The smallest tree was run first (5 replicates for three small trees: 5 to 21 s; one replicate for three mid-size trees: 43 to 57 s). Tyrosinase_v2 was the largest: 38.6 CPU hours; tasks of 2 replicates took 35 to 67 min (elapsed). It finished within a day with 8 to 16 tasks in parallel (the account CPU limit held the number at 8 to 16 running).
- Sizing: 15 groups ran as one task of 100 replicates (1 to 40 min of run time each). The project guide asks for about 1 to 1.5 h per task. That was not met for these small trees: one task per tree was chosen because each tree needs well under 1 h of CPU time. The three mid trees (2 tasks of 50, about 33 to 38 min each) and tyrosinase_v2 (tasks of 35 to 67 min) are shorter or equal to the guide.
- All steps finished. None remains.

## 5. Problems and open points

- Term (b) as exact-set equality is strict for large targets: a single leaf that moves in or out gives a miss. For 9 steps the median Jaccard is 0.95 or more while (b) is below 0.80 (`phytoene_synthase_v2`, `phytoene_desaturase`, `cart`, `tdh_id80`, `t3hn_reductase`, `scytalone_dehydratase_v2_allplace`, `laccase_diphenol_v2_allplace`, `asp_melanin_tyrosinase`, `ddgs_stored`). The label of these steps depends on this reading. The owner should say whether (b) means exact target or a Jaccard cut (UNVERIFIED which one is meant).
- `t4hn_reductase`: the rule finds a target in only 48 of 100 trees (smallest-side rule). `t3hn_reductase` on the same trees has a target in 100 of 100 (largest-free rule, 5 leaves). Both use the same alignment and trees; only the rule and the labelled leaves differ.
- Test runs: a first test with seed 9001 (5 replicates for three small trees, 1 replicate for three mid trees) was used for timing only. Their time files are in `results/step5/pigment_term_b/timing_test/`. The replicates were overwritten by the real task 1 (same file name). A test run of one tyrosinase replicate was cancelled at 21 min; its time was not obtained.
- Bootstrap trees are NNI trees from the same alignment. They test search stability. They do not test the choice of representatives (rebuild with other seeds was not done) (UNVERIFIED effect).
- The (a) leaf count is the leaf count of the whole tree file, as in the exclusivity note. Not compared with the DNA repair definition (UNVERIFIED).
- The `ddgs` comparison (3 of 100 stored against 50 of 50 rebuilt) used the exact-equal count for the stored tree. For the rebuilt tree the earlier note says "the target equals the best-tree target in all 50 NNI trees". I read this as the same measure (UNVERIFIED).

## 6. Not done here

- No rebuild of any tree, no new placement, no change to a report, heatmap or label file.
- hppd_v2, hmga, the PKS steps, ggpp_synthase and omt_v2 were not run again.
- No bootstrap with 100 replicates of the rebuilt ddgs tree.

## 7. Files

- Table: `analysis/pathway_census/results/step5/pigment_term_b/term_b_table.tsv`.
- Per group: `results/step5/pigment_term_b/<group>/term_b.json`, `bootstrap_nni/bs_*.time`, `bootstrap_nni_all.bootstraps.zst` (100 trees), `<step>/clade_members.tsv`, `<step>/clade_report.json`, `ref.raxml.bestTree`, `ref.raxml.bestModel`. The alignments are not in git (copies of the originals named in `steps.tsv`).
