---
title: "Pigment trees: larger ggpp_synthase and omt_v2 trees, stability and rogue leaves"
subtitle: "Branch pathway-census-pigment-replace. PROVISIONAL. Owner decision of 2026-11-28."
date: 2026-11-28
---

::: {.callout-important}
## Status and limits

- MEASURED = computed from files named here. UNVERIFIED = not tested. PROPOSED = my choice. All results are PROVISIONAL.
- No push, no merge, no deletion, no change to `reports/`, `docs/` (except this note and its tables) or `wt_realdata`. The 50-replicate trees of the earlier note are kept as records.
- One tree per step was built at the larger size. A second larger tree with another seed was not built. The effect of the random draw of representatives on the larger tree is UNVERIFIED.
- Bootstrap number differs: old trees and larger trees have 100 NNI replicates. The earlier rebuilt trees have 50. Medians of Jaccard are comparable. The fraction of trees with the exact best-tree target is less comparable at 50 against 100 replicates.
- The three terms of the stability rule are not defined in detail in the files I read. My reading is in section 3 (PROPOSED).
:::

## 1. Change to the design

- "Lower identity" gives fewer clusters, not more. MEASURED (`cluster_scan.tsv`, clusters at identity 0.5/0.6/0.7/0.8/0.9: ggpp_synthase 474/1,291/2,268/3,856/6,559; omt_v2 67/202/413/838/1,534). The draw was limited by the cap of 300 representatives, not by clusters.
- Change (PROPOSED): raise the cap and raise the identity so that the cap can be reached. ggpp_synthase: identity 0.6, cap 650. omt_v2: identity 0.8, cap 600. Old runs: identity 0.5 and 0.7, cap 300. So the larger trees use a different clustering identity as well as more leaves.
- Same as before: input `pigment_v2/<tree>/domains.faa` (fixed extraction), stratified draw by phylum (seed 1), same reference, decoy, named-member and outgroup files, mafft --auto, clipkit smart-gap, raxml-ng LG+G4 `pars{2}` seed 1, same clade rules, epa-ng 0.999/10000, 100 NNI bootstrap (20 tasks of 5, seeds 3001 to 3020). omt_v2 keeps its 6 outgroup leaves. No outgroup was added.
- Old-tree bootstrap: the stored alignment, tree and model of `pigment_replace/<tree>` (375 and 311 leaves) were copied to `pigment_v2_large/old_<tree>/`. 100 NNI replicates (seeds 2001 to 2020). It was possible for both trees.
- Memory request of the two rebuilds was lowered from 12 GB to 6 GB with `scontrol` while queued (the group memory limit blocked them). Both ran. Placement jobs used 12 GB, 2 CPUs. All jobs: partition intel, 1 to 4 CPUs.

## 2. Results (MEASURED)

Scripts: `analysis/pathway_census/curation_scripts/pigment_v2/` (`cluster_scan.sbatch`, `chain_large.sh`, `stability_rogue.py`, `run_stability_large.sh`, `finalize_large.sh`). Tables: `docs/superpowers/notes/2026-11-28-pigment-larger-trees-tables/`. Full folders (not in git): `results/step5/pigment_v2_large/`.

| Item | ggpp old | ggpp rebuilt-50 | ggpp larger | omt_v2 old | omt_v2 rebuilt-50 | omt_v2 larger |
|---|---|---|---|---|---|---|
| Leaves | 375 | 375 | 725 | 311 | 311 | 611 |
| Representatives | 300 | 300 | 650 | 300 | 300 | 600 |
| Trimmed columns | 1,696 | 1,588 | 1,734 | 626 | 614 | 684 |
| Final log-likelihood | not read | -177,787.5 | -308,239.5 | not read | -99,898.6 | -159,919.4 |
| Target leaves | 190 | 339 | 401 | 134 | 159 | 387 |
| Target as share of leaves | 50.7% | 90.4% | 55.3% | 43.1% | 51.1% | 63.3% |
| Bootstrap trees | 100 | 50 | 100 | 100 | 50 | 100 |
| Bootstrap trees with a target | 100 | 50 | 100 | 100 | 50 | 100 |
| Trees with the exact best-tree target | 0 | 0 | 0 | 1 | 0 | 29 |
| Jaccard to best-tree target, median / min | 0.70 / 0.19 | 0.47 / 0.19 | 0.60 / 0.24 | 0.93 / 0.06 | 0.09 / 0.02 | 0.95 / 0.005 |
| Trees with Jaccard 0.9 or more | 6 | 5 | 6 | 56 | 15 | 60 |
| Queries placed in target (of 52,479 / 14,441) | 31,296 (59.6%) | 51,393 (97.9%) | 30,799 (58.7%) | 11,733 (81.2%) | 12,883 (89.2%) | 12,885 (89.2%) |
| Genomes with target protein | 21,958 | 22,089 | 22,025 | 10,449 | 10,628 | 10,629 |

Old and rebuilt placement counts are from `pigment_v2` (`oldtree`, `newtree_place`); larger from `pigment_v2_large/<tree>/newtree_place`. The old and rebuilt-50 stability of the earlier note is reproduced by `stability_rogue.py` (ggpp rebuilt: 339, 0 of 50, median 0.4678, equal to the earlier file).

Anchor leaves that change clade (`boundary_large_vs_*.json`). ggpp_synthase has 75 anchors shared (2 references, decoys, named members). omt_v2 has 11 (1 reference, 6 outgroups, decoys, named members; 1 unlabelled).

| Comparison | ggpp_synthase | omt_v2 |
|---|---|---|
| Larger vs old: anchors that change clade | 1 of 75 (A0A1U8QLG8, target to no clade) | 0 of 11 |
| Larger vs rebuilt-50: anchors that change clade | 31 of 75 (30 named members leave the target; Q6F5E6 and B2DBE9 enter it; W6QAE7 and others in the json) | 0 of 11 |
| Shared leaves that change label, larger vs old / vs rebuilt-50 (all roles) | 7 of 174 / 83 of 189 | 5 of 177 / 2 of 190 |
| Named members outside the target (larger / old / rebuilt-50) | 30 / 29 / 3 | not applicable (members stay unlabelled) |
| Genomes with target, larger vs old: lost / gained | 17 / 84 | 0 / 180 |
| Genomes with target, larger vs rebuilt-50: lost / gained | 70 / 6 | 0 / 1 |
| Query label changes, larger vs old / vs rebuilt-50 | 3,519 / 21,644 | 1,243 / 96 |

Reading: the larger ggpp_synthase tree agrees with the OLD tree on the anchors (1 of 75 differ) and disagrees with the rebuilt-50 tree (31 of 75). So the rebuilt-50 target (339 leaves, 90.4%) was the outlier of the three. UNVERIFIED why. The larger ggpp target holds 33 named members; the old tree 34 (earlier note); the rebuilt-50 tree 60.

## 3. Label under the provisional rule

Reading of the three terms (PROPOSED): (a) target leaves / all leaves of the best tree is 0.90 or less; (b) share of bootstrap trees whose target equals the best-tree target is 0.80 or more; (c) share of the step's queries placed in the target is 0.50 or more.

| Tree | (a) target share | (b) exact target in bootstrap trees | (c) queries in target | Label |
|---|---|---|---|---|
| ggpp_synthase old | 50.7% pass | 0% fail | 59.6% pass | family present |
| ggpp_synthase rebuilt-50 | 90.4% fail | 0% fail | 97.9% pass | family present |
| ggpp_synthase larger | 55.3% pass | 0% fail | 58.7% pass | family present |
| omt_v2 old | 43.1% pass | 1% fail | 81.2% pass | family present |
| omt_v2 rebuilt-50 | 51.1% pass | 0% fail | 89.2% pass | family present |
| omt_v2 larger | 63.3% pass | 29% fail | 89.2% pass | family present |

Term (b) fails on every tree. If term (b) is read as "Jaccard 0.9 or more in 80% of trees" it also fails on every tree (ggpp: 6, 5, 6 of 100 or 50; omt_v2: 56, 15 of 50, 60 of 100). Term (c) counts queries placed in the target. It does not test "exclusive" against other steps; that reading is UNVERIFIED.

## 4. Rogue leaves (diagnostic only, not the label)

Method: for each bootstrap tree with a target, a leaf "switches" when its in-target status differs from its status in the best tree. References are never pruned. Pruning removes the top k switching leaves from the bipartitions of the best tree and all bootstrap trees (no new tree search) and recomputes the target (`*.rogue.tsv`, `*.json`).

| Tree | Leaves switching in 10% or more of trees | in 30% or more | Highest switch fraction | Median Jaccard after pruning 0 / 20 / 80 leaves | Exact-target trees after pruning 0 / 20 / 80 leaves |
|---|---|---|---|---|---|
| ggpp old | 172 of 375 | 68 | 0.89 | 0.70 / 0.77 / 0.94 | 0 / 0 / 2 of 100 |
| ggpp rebuilt-50 | 297 of 375 | 253 | 1.00 (4 leaves) | 0.47 / 0.49 / 0.59 | 0 / 0 / 0 of 50 |
| ggpp larger | 613 of 725 | 445 | 0.70 | 0.60 / 0.63 / 0.71 | 0 / 0 / 0 of 100 |
| omt_v2 old | 135 of 311 | 133 | 0.51 | 0.93 / 0.93 / 0.87 | 1 / 10 / 17 of 100 |
| omt_v2 rebuilt-50 | 160 of 311 | 149 | 0.78 | 0.09 / 0.10 / 0.16 | 0 / 0 / 0 of 50 |
| omt_v2 larger | 363 of 611 | 363 | 0.62 | 0.95 / 0.99 / 1.00 | 29 / 37 / 62 of 100 |

Reading:

- Switching is spread over most leaves, not a few. In ggpp larger, 613 of 725 leaves switch in at least 10% of trees. Pruning the 80 top leaves does not bring the exact-target share above 0 in any ggpp tree (old: 2 of 100). So the instability does not come from a few rogue leaves in ggpp_synthase. MEASURED.
- In omt_v2 larger, the 80 top leaves are all representatives. After pruning them, 62 of 100 trees have the exact target. This is still under 80%, and the pruned best target is 307 leaves, not 387. It is a diagnostic, not a label.
- The leaves that switch are almost all representatives. Named members rank high only in ggpp rebuilt-50 (B2DBE9, Q6F5E6 switch in all 50 trees).
- The top switching leaves of omt_v2 are the same ids in the rebuilt-50 and larger trees (for example F42A01DE_007972-T1, F091BCB4_006847-T1). UNVERIFIED what they have in common.

## 5. Old trees

Bootstrap on the stored old alignments was possible. Results are in the first column of the tables in sections 2 and 3. The old omt_v2 tree is the most stable omt_v2 tree by median Jaccard (0.93), but the exact best-tree target appears in 1 of 100 trees. The old ggpp_synthase tree is more stable than the rebuilt-50 tree (median 0.70 against 0.47) and as stable as the larger tree (0.60). The old tree also fails term (b). So the instability of the rebuilt trees was partly present in the old trees. The cause of the lower value in rebuilt-50 omt_v2 (0.09) is UNVERIFIED; the larger tree has 0.95.

## 6. Recommendation (PROPOSED)

Keep "family present" for ggpp_synthase and omt_v2. Reason, measured: term (b) of the rule fails on all six trees, and pruning rogue leaves does not change that for ggpp_synthase.

Two remarks for the owner:

- omt_v2: the larger tree is much more stable than the rebuilt-50 tree (median Jaccard 0.95 against 0.09; 29 of 100 exact against 0 of 50), and the anchors do not move. It still fails term (b). A larger tree or another seed could pass. UNVERIFIED. The calls of the larger tree (12,885 of 14,441 queries in target, 10,629 genomes) differ from the old tree by 1,243 query labels.
- ggpp_synthase: the larger tree reproduces the old tree on anchors (1 of 75 differ). The rebuilt-50 target is the outlier. The target is unstable under NNI in all three trees (0 of 100, 0 of 50, 0 of 100). I did not find a tree that supports a placed call.

## 7. Failures and open points

- Queue wait: jobs waited on `AssocGrpMemLimit` and `AssocGrpCpuLimit`. Lowering the rebuild memory to 6 GB let them start. No job failed.
- Not done: second seed of the representative draw; a rule definition from the owner (section 3); a check of the 17 genomes lost in ggpp larger against old; a test of other clade rules; the decoy leaves of the larger ggpp tree.
- Placement of the old tree uses the same new domains and epa-ng setting as the larger tree, so the placement columns compare trees only.


## Correction 2026-11-29 (owner)

Term (c) of the rule is exclusivity, not the share of queries in the target: at least 50% of the step's proteins in the target are exclusive to the step (not also in another step's target). The column '(c) queries in target' above is the share of queries in the target. It is not the owner's term. Exclusivity was not computed for ggpp_synthase and omt_v2 here. The label 'family present' rests on term (b), which fails on all six trees, and does not depend on term (c).
