---
title: "Joint multicopper oxidase tree rebuilt at 0.7 identity (cap 300, step-stratified)"
subtitle: "Owner decision 3 of 2026-11-27; the 0.5 tree is kept as a record. PROPOSED sampling, PROVISIONAL."
date: 2026-11-27
---

::: {.callout-important}
## Status and limits

- Labels: MEASURED = from a file or log named here; PROPOSED = a choice; UNVERIFIED = not checked. All PROVISIONAL.
- Same candidate union, references, decoys, named leaves, HMMs and floors as `2026-11-27-ros-metal-placement-mco-joint.md` (the 0.5 tree, kept). Same method: mmseqs2 `-c 0.8`, step-stratified draw, mafft, `clipkit gappy -g 0.9`, raxml-ng LG+G4 with 2 starts, no outgroup, epa-ng all placements, NNI bootstrap with 100 replicates.
- The target counts depend on the identity. `laccase_abr2` has 1,154 hits in its target (12.0%) at 0.7 and 2,023 (21.0%) at 0.5. The Fet3 hits near ABR1 fall from 444 to 262. These numbers move with the sampling; none is a biological estimate.
- Target = tree region, not an ortholog set. `ferroxidase_fet3` has no target ("family present").
:::

Record: `results/step5/ros_metal/mco07_joint/`.

## 1. Sampling (MEASURED)

mmseqs2 on 47,219 domains: 0.5 gives 167 clusters, 0.7 gives 1,308 (cap 300 applies). The cap is shared over the steps by water-filling (`stratified_reps.py`), then drawn by phylum inside a step (seed 1):

| Step (best step of the cluster representative) | Clusters | Drawn | Domains in these clusters | Domains in clusters of the drawn representatives |
|---|---|---|---|---|
| ferroxidase_fet3 | 1,013 | 132 | 35,270 | 3,605 (10.2%) |
| laccase_abr2 | 259 | 132 | 9,630 | 3,338 (34.7%) |
| mco_abr1 | 35 | 35 (all) | 1,917 | 1,917 (100%) |
| laccase_diphenol | 1 | 1 (all) | 402 | 402 (100%) |

- **mco_abr1 and laccase_diphenol are now represented as follows.** All 35 `mco_abr1` clusters are leaves (at 0.5 there were 3). The single `laccase_diphenol` cluster is one leaf (402 domains; the cluster is the same as at 0.5; the three references are separate leaves).
- 9,262 of 47,219 domains (19.6%) are in a cluster whose representative is a leaf. Clusters with more than one best step: ferroxidase_fet3 1, mco_abr1 2.
- By phylum (clusters): Ascomycota 1,085; Basidiomycota 146; Mucoromycota 42; Chytridiomycota 25; Kickxellomycota 3; Mortierellomycota 3; 4 other phyla with 1 each.
- Nearest labelled leaf of each representative: median patristic distance 1.43, quartiles 0.99 and 1.82, maximum 4.78 (0.5 tree: median 3.84).

## 2. Tree (MEASURED)

| Item | Value |
|---|---|
| Leaves | 330 = 13 references + 7 decoys + 10 named + 300 representatives |
| Alignment | mafft `--auto` 1,992 columns; clipkit gappy 0.9: 822 columns, 32.56% gaps (smart-gap: 1,642 columns, 65.20% gaps; not used) |
| Search | raxml-ng 2.0.4, LG+G4, alpha 1.163, 8 threads; log-likelihood -253,227.96; 1,136.1 s |
| Bootstrap | **NNI** (`--opt-topology nni`), 100 replicates (25 tasks of 4, 1 thread, 144 to 238 s per task; job 32511799). The standard search was not run. |

## 3. Targets and hits in target

| Step | Refs isolated | Target leaves | Rows | In target | Other side | Unassigned |
|---|---|---|---|---|---|---|
| laccase_abr2 | yes | 9 (1 ref, 8 reps) | 9,631 | 1,154 (12.0%) | 8,477 | 0 |
| mco_abr1 | yes | 37 (2 refs, 35 reps) | 1,918 | 1,915 (99.8%) | 3 | 0 |
| laccase_diphenol | yes | 4 (3 refs, 1 rep) | 402 | 402 (100%) | 0 | 0 |
| ferroxidase_fet3 | **no** (smallest side 165 leaves) | none | 35,539 | no clade | | |

Genomes (of 23,376): laccase_abr2 hit 4,923, assigned 1,128 (4.8%); mco_abr1 hit 1,897, assigned 1,895; laccase_diphenol 215 and 215. Fet3 hits in the `mco_abr1` target: 254 that also hit `mco_abr1` plus 8 Fet3-only = 262 of 35,539 (0.7%); 35,277 in no target (0.5 tree: 444 and 35,095).

## 4. NNI bootstrap stability (MEASURED, `bootstrap_nni/stability.tsv`; last line of the tool output belongs to the PKS tree)

| Step | Trees with a target | Same leaf set as the best tree |
|---|---|---|
| ferroxidase_fet3 | 27 of 100 | 0 of 100 |
| laccase_abr2 | 100 of 100 | 67 of 100 |
| mco_abr1 | 100 of 100 | 41 of 100 |
| laccase_diphenol | 100 of 100 | 68 of 100 |

(0.5 tree: ferroxidase_fet3 2/100; the others 100/100.)

## 5. Timing (MEASURED)

| Stage | Time | Resources |
|---|---|---|
| mmseqs 0.7 and step-stratified draw | about 2 min | 4 threads, login node |
| Prepare (job 32511438): mafft, clipkit, raxml-ng, clades | 19 min 37 s; raxml-ng 1,136 s | 8 CPUs |
| Placement (job 32511798) | 6 min 0 s, max RSS 1.2 GB | 8 CPUs |
| NNI bootstrap (job 32511799) | 144 to 238 s per task | 25 x 1 CPU |

## 6. Decisions recorded (owner, 2026-11-27)

- `laccase_abr2` keeps its target label (tree region; 9 leaves here).
- The 262 (0.7) or 444 (0.5) Fet3 hits near ABR1 do **not** count as MCO-ABR1 type. `ferroxidase_fet3` stays "family present".

## Update (owner decision 3, later 2026-11-27)

This 0.7 tree is carried forward; the 0.5 tree is record only. After the extraction fix the placement was re-run on this tree (`mco07_fix/`; section "MCO" of `2026-11-27-ros-metal-extraction-fix-and-sod-extra-tree.md`). The tree itself was not rebuilt.
