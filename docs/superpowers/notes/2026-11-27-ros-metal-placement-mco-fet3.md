---
title: "Census step 5, joint tree 5: multicopper oxidase (ferroxidase_fet3 on the melanin tree)"
subtitle: "Check of the melanin multicopper oxidase trees, and a placement-only run of the Fet3 hits. PROVISIONAL."
date: 2026-11-27
---

::: {.callout-important}
## Status and limits

- All results are PROVISIONAL. Labels: MEASURED = read from a file or log named here; PROPOSED = a choice made here; UNVERIFIED = not checked.
- **No tree was built and no melanin run was repeated.** The melanin tree `mco_abr1` was copied read-only from the worktree `DeltaGain_Fungi_wt_step5b` (branch `pathway-census-step5-other`). Only the placement of the Fet3 hits was run here.
- **The "target" of `ferroxidase_fet3` on this tree is my definition (PROPOSED).** It is the 8-leaf side that holds 5 of the 7 Fet3 references and 3 other Fet3-type named leaves. The melanin run did not define a Fet3 target.
- **The tree has no representative of the Fet3 hits.** The 8-leaf side holds 0 representatives. The 104 representatives were drawn from the 1,918 `mco_abr1` hits, all of them Ascomycota. 4,689 of 35,526 placements (13.2%) have a pendant length above 1.0.
- Target = tree region, not an ortholog set. Nothing here shows that a protein is a ferroxidase.
:::

Record: `analysis/pathway_census/results/step5/ros_metal/mco_fet3/`. Script: `curation_scripts/ros_metal_placement/mco_check.py`, `slurm/place_on_existing_tree.sbatch`.

## 1. Which multicopper oxidase trees exist in the melanin branch (MEASURED, `results/step5/other_steps_summary.tsv` of `pathway-census-step5-other`)

| Tree | Identity | Domains | Representatives | Leaves | Roles |
|---|---|---|---|---|---|
| `melanin_dhn/mco_abr1` | 0.8 | 1,918 | 104 (1 phylum) | 124 | 2 references, 2 decoys, 10 named, 6 outgroups, 104 representatives |
| `melanin_dhn/laccase_abr2` | 0.7 | 9,631 | 260 (2 phyla) | 267 | 1 reference, 1 decoy, 5 named, 260 representatives |
| `melanin_ldopa/laccase_diphenol_v2` | 1.0 (coverage 1.0) | 402 | 67 (1 phylum) | 87 | 3 references, 1 decoy, 10 named, 6 outgroups, 67 representatives |

- Fet3 references of `ferroxidase_fet3` (7): P38993, P43561, Q09920, P78591, E9R598, Q4PIF8, I1RMG9. In `mco_abr1`: 5 are leaves (P38993 as decoy; Q09920, P78591, E9R598, I1RMG9 as named leaves); P43561 (FET5) and Q4PIF8 (FER1, Mycosarcoma maydis) are not. In `laccase_abr2`: 0 of 7. (`laccase_diphenol_v2` was not checked.)
- On `mco_abr1` the smallest side that holds the 5 Fet3 leaves has 8 leaves: P38993 (S. cerevisiae FET3), E9R598 (A. fumigatus fetC), I1RMG9 (G. zeae FET3), P78591 (C. albicans FET3), Q09920 (S. pombe fio1), K7NCS2 (Epichloe festucae fetC), Q6CII3 (K. lactis FET3), Q96WT3 (C. glabrata FET3). It holds 7 named leaves, 1 decoy and 0 representatives (MEASURED, `mco_check.py`). The UniProt text of all 8 names an iron transport multicopper oxidase.
- Overlap of candidate proteins (MEASURED, candidate tables of the melanin and ROS/metal searches): `ferroxidase_fet3` has 35,539 proteins; 254 of them are also `mco_abr1` hits (13.2% of the 1,918 `mco_abr1` hits; 0.7% of the Fet3 hits); 0 are `laccase_abr2` hits (of 9,631) and 0 are `laccase_diphenol` hits (of 402).

## 2. Placement of the Fet3 hits (MEASURED)

- Domains: 35,539 rows, 35,526 cut (13 failures), 20,672 genomes; extraction 5 min 14 s (job 32504383, 8 CPUs).
- Method: `hmmbuild --symfrac 0` of the trimmed alignment of `mco_abr1` (copied; the tree, model and alignment are unchanged), `hmmalign` of the domains in 8 parts, epa-ng 0.3.8 with `--filter-acc-lwr 0.999 --filter-max 10000`, `upo_place assign --min-lwr 0.5 --max-pendant 1.0`. Clade file: the 8 Fet3 leaves are `target`; all other 116 leaves are `decoy` (PROPOSED).
- Job 32504430: 3 min 47 s, 8 CPUs, max RSS 0.78 GB.

| Call | Proteins | Share of 35,526 |
|---|---|---|
| target (the 8-leaf Fet3 side) | 33,264 | 93.6% |
| other side (any of the 116 other leaves) | 2,252 | 6.3% |
| unassigned (LWR under 0.5) | 10 | 0.03% |

- Genomes with a placed Fet3 domain: 20,665 of 23,376 (88.4%); with a target call: 19,777 (84.6%). By class (`mco_fet3/class_table.tsv`; denominator: genomes of the class): Sordariomycetes 5,448 of 5,981; Eurotiomycetes 2,851 of 3,201; Pichiomycetes 2,918 of 2,929; Dothideomycetes 2,318 of 2,724; Saccharomycetes 2,533 of 2,560; Agaricomycetes 1,222 of 1,844; Tremellomycetes 396 of 556; Lecanoromycetes 328 of 478; Microbotryomycetes 62 of 318; Mucoromycetes 235 of 273.
- Pendant length (MEASURED): median 0.497, 95th percentile 1.513. 4,689 placements (13.2%) have a pendant above 1.0. Long pendants mean that the protein is far from every leaf of this tree. The call is then only "closest to this region".

## 3. What is needed for a proper joint multicopper oxidase tree (PROPOSED; not done)

1. A joint candidate set: the `ferroxidase_fet3` hits (35,539), the `mco_abr1` hits (1,918) and the `laccase_abr2` hits (9,631) as one union, with the melanin references (ABR1, ABR2 and the diphenol laccases) and the 7 Fet3 references as labelled leaves. This needs a new tree. The melanin runs must stay unchanged.
2. Representatives drawn from that union, step-stratified (`curation_scripts/ros_metal_placement/stratified_reps.py`), so that the Fet3 region has representatives from more than Ascomycota.
3. The missing Fet3 references FET5 (P43561) and FER1 (Q4PIF8, a basidiomycete) as leaves.
4. A decision on the Fet3 target: the 8-leaf side used here, or a side bounded by the ABR1 and ABR2 references of a joint tree.
5. Time: this placement took 3 min 47 s for 35,526 domains. A new tree of about 300 leaves took 20 to 50 min of raxml-ng on the other trees of this run (4 to 8 CPUs).

## 4. Not done here

- A joint tree with the melanin multicopper oxidase steps (needs the owner's go-ahead; "do not rerun melanin").
- A placement of the ROS/metal laccase-like decoys (L-ascorbate oxidase, bilirubin oxidase) on this tree.
- Bootstrap (the melanin tree has none in this branch for this step; UNVERIFIED).
- A check of `laccase_diphenol_v2` for Fet3 leaves.
