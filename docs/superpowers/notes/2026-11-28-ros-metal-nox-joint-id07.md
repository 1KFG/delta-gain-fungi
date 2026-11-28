---
title: "NOX and ferric reductase joint tree rebuilt at 0.7 identity"
subtitle: "Owner decision of 2026-11-28; the 0.5 tree (nox2_joint) is kept as a record. PROVISIONAL."
date: 2026-11-28
---

::: {.callout-important}
## Status and limits

- Labels: MEASURED = from a file or log named here; UNVERIFIED = not checked. All PROVISIONAL.
- Same method as `nox2_joint` except the clustering identity (0.7 instead of 0.5): fixed extraction (the 248,282 domains of `nox2_joint`, cut from the protein files of the search chunk manifest, copied unchanged), mmseqs2 `-c 0.8`, step-stratified draw of 300 (seed 1, cluster groups from `nox2_scores_groups.tsv`), mafft `--auto`, `clipkit gappy -g 0.9`, raxml-ng LG+G4 with 2 parsimony starts, no outgroup, epa-ng `--filter-acc-lwr 0.999 --filter-max 10000`, NNI bootstrap with 100 replicates, `upo_place assign --min-lwr 0.5 --max-pendant 1.0`.
- Target = tree region, not an ortholog set. The target counts depend on the sampling. None is a biological estimate.
- The `ferric_reductase` step has no target in the best tree in both trees (it needs no label change).
- Placement ran in the session job (4 CPUs). The SLURM jobs stayed pending (`AssocGrpCpuLimit`). The first local placement attempt failed (see section 5).
:::

Record: `analysis/pathway_census/results/step5/ros_metal/nox07_joint/` (old tree: `nox2_joint/`).

## 1. Sampling (MEASURED)

mmseqs2 on 248,282 domains: 0.5 gives 5,146 clusters, 0.7 gives 15,800.

| Step (best step of the cluster) | Clusters at 0.5 / 0.7 | Drawn at 0.5 / 0.7 | Domains in clusters with a leaf at 0.7 |
|---|---|---|---|
| nox_a | 2 / 4 | 2 / 4 (all) | 12,198 of 12,198 |
| nox_b | 2 / 5 | 2 / 5 (all) | 7,344 of 7,344 |
| ferric_reductase | 5,142 / 15,791 | 296 / 291 | 4,667 of 228,740 (2.0%) |

- In total 24,209 of 248,282 domains (9.8%) are in a cluster with a leaf (0.5 tree: 41,645, 16.8%, from the earlier note).
- The `nox_a` and `nox_b` groups use the plurality of the NOX-best members of a cluster, as for `nox2_joint`.

## 2. Tree (MEASURED)

| Item | `nox2_joint` (0.5) | `nox07_joint` (0.7) |
|---|---|---|
| Leaves | 326 = 14 refs + 2 decoys + 10 named + 300 reps | 326 (same composition) |
| Alignment, trim | mafft 2,705 columns; gappy 956 | mafft 2,674 columns; gappy 958 |
| raxml-ng | 1,512 s, logL -283,929.0 | 3,191.6 s, logL -282,650.7, alpha 1.745, 4 threads |
| NNI bootstrap task time | 277 to 387 s | 232 to 376 s (25 tasks of 4, 1 CPU) |
| Placement | 67 min, 4 CPUs | 65 min total (about 12 min epa-ng placing 248,282 queries), 4 CPUs |

The raxml-ng time is not comparable: the 0.7 run shared the node with other jobs (UNVERIFIED as the cause).

## 3. Before and after per step (MEASURED; `compare_vs_nox2.tsv`, `label_rule.tsv`)

Rows in target use the rows of the step as denominator. Genomes: 23,376.

| Step | Rows | Target leaves before / after | Rows in target before / after | Genomes with a protein in target before / after | Bootstrap trees with a target before / after | Median Jaccard before / after | Label before / after (rule) |
|---|---|---|---|---|---|---|---|
| nox_a | 12,302 | 10 / 14 | 12,302 / 12,302 | 11,919 / 11,919 | 100 / 100 of 100 | 1.00 / 0.93 | target / target |
| nox_b | 8,904 | 9 / 12 | 8,904 / 8,904 | 8,848 / 8,848 | 100 / 100 of 100 | 0.90 / 1.00 | target / target |
| ferric_reductase | 229,497 | none / none | no clade | no clade | 14 / 16 of 100 | n/a | family present / family present |

- Same leaf set as the best-tree target in the NNI replicates: nox_a 53 of 100 before, 43 of 100 after; nox_b 44 before, 60 after.
- The nox_a target (14 leaves) and the nox_b target (12 leaves) share 0 leaves. Proteins that are target for more than one step: 0.
- Not placed or failed: 0 of 248,282 (candidate rows = placements + extraction failures, for nox_a and nox_b).
- Exclusive share (rows with no hit of another step): nox_a 1.000, nox_b 0.728, ferric_reductase 0.989 (unchanged).

Ferric reductase hits by placement (`joint_report/hit_pattern_vs_target.tsv`, 229,497 rows):

| Placement | Before (0.5) | After (0.7) |
|---|---|---|
| in a NOX target (nox_a, nox_b, or both with nox_b) | 6,354 (493 + 3,440 + 2,421) | 6,310 (616 + 3,273 + 2,421) |
| in no target | 223,143 | 223,187 |

## 4. Labels and the owner rulings

- **No label changes under the provisional rule.** nox_a and nox_b stay `target`; `ferric_reductase` stays `family present` (no target in the best tree; a target in 16 of 100 NNI trees, under 80%).
- Owner ruling: nox_a, nox_b and `pca1_cd_atpase` keep target labels regardless of the rule. For nox_a and nox_b the rule gives `target` on the new tree, so the ruling and the rule agree. `pca1_cd_atpase` is on the `p1b2_joint` tree, which this work did not touch; its last rule result is `target` (note `2026-11-28-ros-metal-rebuilt-trees-and-sod-floor-140.md`). The rule would not change any of the three.
- `results/step5/ros_metal/step_labels.tsv`: `nox07_joint` rows added as "carried forward"; `nox2_joint` rows set to "RECORD ONLY (0.5 identity tree, replaced by nox07_joint)".

## 5. Failures and notes

- The cluster job (SLURM 32538440) and the placement job (32541025) stayed pending on `AssocGrpCpuLimit` and were cancelled. Clustering, prepare and placement ran in the session job (4 CPUs). The NNI bootstrap ran on SLURM (job 32540625, 25 tasks, 1 CPU each).
- First local placement attempt: `hmmalign` was killed (message `Killed`). The cause is not known (UNVERIFIED; the session job shared its 8 GB limit with other processes). Its logs are in `nox07_joint/failed_attempt1/`. The second attempt ran with the same settings and finished.
- `ferric_reductase` references are not isolated in either tree (no clade file; the placement script skips it).

## 6. Not done here

- No support-value review beyond the FBP and TBE trees (`bootstrap_nni/support_bootstrap_nni.raxml.supportFBP`, `.supportTBE`).
- No gap fraction measured for the trimmed alignment (not read from the log).
- No second identity (for example 0.9) and no larger cap for `ferric_reductase`.
- The 0.5 tree files were not changed.
