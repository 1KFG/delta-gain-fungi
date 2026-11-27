---
title: "Joint trees re-run without outgroups, step labels, and ferric reductase count without NOX-type hits"
subtitle: "Owner decisions of 2026-11-27, items 1 to 4b. PROVISIONAL."
date: 2026-11-27
---

::: {.callout-important}
## Status and limits

- Labels: MEASURED = read from a file named here; PROPOSED = a choice; UNVERIFIED = not checked. All PROVISIONAL.
- **The outgroups were not removed from the alignment or the tree.** No new tree was built. The outgroup leaves stay in the tree as unlabelled leaves (SOD 6, NOX 4, P1B 6, NRPS 3). They no longer bound a target. The clade rule and the assignment of the saved epa-ng placements were re-run. A full re-tree without the outgroup sequences was not done (UNVERIFIED effect).
- Rooting for display: none. The trees are used unrooted. The target rule uses bipartitions and does not use a root.
- Deviations from the melanin method, kept by owner decision: `clipkit gappy -g 0.9` (SOD, NOX, P1B; smart-gap kept 76 to 91% gaps) and a step-stratified draw of representatives (NOX). The NRPS tree used smart-gap.
- Files: `results/step5/ros_metal/<tree>/no_outgroup/` (clade files, `assign.*.tsv`, `calls_noog.tsv`), `bootstrap/stability_noog.tsv`, `step_labels.tsv`.
:::

## 1. Targets before and after dropping the outgroups (MEASURED, `no_outgroup/clade_report.json`)

| Step | Target leaves with outgroups | Without outgroups | Change |
|---|---|---|---|
| sod_cuzn | 7 (6 refs, 1 rep) | 10 (6 refs, 4 reps) | larger |
| sod_cu_only | 249 | 249 | none |
| ccs1 | 59 | 60 | +1 |
| nox_a | 7 | 7 | none |
| nox_b | 6 | 6 | none |
| ferric_reductase | 290 | 290 | none |
| cu_atpase_p1b | none | 310 of 311 leaves (4 refs, 306 reps; the other side is the Pca1 leaf) | a target exists, but it is the whole tree except one leaf; it shares 152 leaves with the `pca1_cd_atpase` target |
| pca1_cd_atpase | 153 | 153 | none |
| nrps_ferrichrome_type | none | none (smallest side with the references: 105 leaves; it holds the 2 coprinoferrin references) | none |
| nrps_fusarinine_type | 7 | 7 | none |
| nrps_coprinoferrin_type | 8 | 18 | larger |

The `sod_cuzn` target is still small (10 of 322 leaves). The named leaf Q12548 still bounds it.

## 2. Counts without outgroups (MEASURED, `no_outgroup/calls_noog.tsv`; denominator: proteins with a row of the step)

| Step | Rows | Target | Other side | Unassigned | Not placed | Before (with outgroups): target / other / unassigned |
|---|---|---|---|---|---|---|
| sod_cuzn | 19,846 | 19,783 | 55 | 0 | 8 | 19,774 / 26 / 38 |
| sod_cu_only | 24,216 | 24,182 | 2 | 27 | 5 | 24,182 / 2 / 27 |
| ccs1 | 19,984 | 19,941 | 38 | 0 | 5 | 19,553 / 38 / 388 |
| nox_a | 12,302 | 12,276 | 25 | 0 | 1 | same |
| nox_b | 8,904 | 8,879 | 22 | 0 | 3 | same |
| ferric_reductase | 229,497 | 208,800 | 20,422 | 131 | 144 | 208,800 / 20,348 / 205 |
| cu_atpase_p1b | 46,534 | 46,485 | 0 | 0 | 49 | no clade |
| pca1_cd_atpase | 21,516 | 20,423 | 1,067 | 0 | 26 | 20,423 / 1,063 / 4 |
| nrps_ferrichrome_type | 24,645 | no clade | | | | no clade |
| nrps_fusarinine_type | 8,845 | 8,815 | 15 | 8 | 7 | same |
| nrps_coprinoferrin_type | 687 | 677 | 8 | 0 | 2 | same |

The `cu_atpase_p1b` target count (46,485 of 46,534) has no meaning as a call: the target is nearly the whole tree.

## 3. Stability over the 20 standard bootstrap trees without outgroups (MEASURED, `bootstrap/stability_noog.tsv`)

| Step | Target exists | Same leaf set as best tree | With outgroups (earlier note) |
|---|---|---|---|
| sod_cuzn | 12 of 20 | 2 of 20 | 9 of 20 |
| sod_cu_only | 18 of 20 | 14 of 20 | 18 of 20 |
| ccs1 | 18 of 20 | 2 of 20 | 17 of 20 |
| ferric_reductase | 4 of 20 | 0 of 20 | 4 of 20 |
| nox_a / nox_b | 20 of 20 / 20 of 20 | 11 / 4 of 20 | 20 / 20 (12 / 4) |
| cu_atpase_p1b | 20 of 20 | 20 of 20 (the whole tree minus Pca1) | 3 of 20 |
| pca1_cd_atpase | 20 of 20 | 0 of 20 | 20 of 20 (0) |
| nrps_ferrichrome_type | 6 of 20 | 0 of 20 | 5 of 20 |
| nrps_fusarinine_type | 20 of 20 | 17 of 20 | 20 of 20 (17) |
| nrps_coprinoferrin_type | 20 of 20 | 0 of 20 | 20 of 20 (0) |

The earlier 20 standard replicates are kept as a record. NNI bootstrap is used for new trees (owner decision 6).

## 4. Step labels (owner decision 3)

`ferric_reductase`, `cu_atpase_p1b` and `nrps_ferrichrome_type` carry the label "family present" (HMM hit; no stable target). All labels are in `results/step5/ros_metal/step_labels.tsv`.

## 5. Ferric reductase count without NOX-type hits (owner decision 4b; MEASURED)

NOX-type = a protein that is `target` in the `nox_a` or `nox_b` clade (same set with and without outgroups). The rows are kept; the count is a separate column.

| Quantity | Value | Denominator |
|---|---|---|
| ferric_reductase rows | 229,497 | proteins |
| of them NOX-type placements | 6,437 (2,421 hit both ferric_reductase and nox_b; 3,426 `nox_b` target; 590 `nox_a` target) | 229,497 (2.8%) |
| ferric_reductase rows excluding NOX-type | 223,060 | 229,497 (97.2%) |
| genomes with a ferric_reductase row | 23,034 | 23,376 (98.5%) |
| genomes with a row after excluding NOX-type proteins | 22,960 | 23,376 (98.2%) |

So excluding the NOX-type proteins removes the only row in 74 genomes. The label stays "family present".
