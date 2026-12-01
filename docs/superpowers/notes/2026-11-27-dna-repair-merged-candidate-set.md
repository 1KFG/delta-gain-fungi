---
title: "DNA repair census: merged candidate set v2 (floor pass 2 rows for xpb and rad16_ggr)"
subtitle: "PROVISIONAL. Pass 1 tables are untouched. Search hits only; no placement in this note."
date: 2026-11-27
author: "Stajich Lab (curation agent, branch pathway-census-dnarepair)"
---

::: {.callout-important}
## Status and limits

- All results are PROVISIONAL. Labels: MEASURED = read from a file or command output; PROPOSED = a choice; UNVERIFIED = not checked.
- The rule table has the owner floors: `xpb` 100, `rad16_ggr` 250, `blm` 733.4 (unchanged). sha256 of `results/step3/dna_repair_all/min_scores.combined.PROVISIONAL.tsv`: `2f75640c06c31fd43238b3da3495d7a67e189fd54a5a41b8be27f74231902f86` (MEASURED, equals the value in the owner message).
- A row is a search hit. It is not a step call.
- The old PROVISIONAL tables (`results/search/dna_repair_full/`, `results/search/dna_repair_floor_pass2/`) were not changed.
:::

## 1. Method (MEASURED)

Script: `curation_scripts/dna_repair/merge_floor_pass2.py` (reads zstd through the `zstd` command).

1. Copy every pass 1 row (24 chunks of `dna_repair_full`) except the rows of `xpb` and `rad16_ggr`.
2. Add the pass 2 rows of `xpb` (score at or above 100) and of `rad16_ggr` (score at or above 250). Each pass 2 row goes to the chunk of its genome in pass 1 (24 chunks, same layout as pass 1; a protein is in one chunk file only, which the joint-tree tools need).
3. `blm`: pass 1 rows only (103 rows at the floor 733.4). The 333,105 pass 2 rows of `blm` are not used.
4. Every kept row is checked against the floor of the rule table. No kept row is below its floor.

## 2. Counts (MEASURED)

| Item | Value |
|---|---|
| Pass 1 rows removed (`xpb`, `rad16_ggr`) | 6,285 and 9,173 |
| Pass 2 rows added | `xpb` 26,654 (floor 100); `rad16_ggr` 23,658 (floor 250) |
| Pass 2 rows below the owner floor, not used | 123,925 (rows of `xpb` and `rad16_ggr`; the `blm` rows are counted apart) |
| Rows in the merged set | 1,869,592 (pass 1 was 1,834,738: 1,834,738 - 6,285 - 9,173 + 26,654 + 23,658) |
| Steps | 81 of 81 |
| Unique proteins | 1,731,135 (pass 1: 1,696,293) |
| Genomes with a hit, `xpb` | 23,061 of 23,376 (98.7%) |
| Genomes with a hit, `rad16_ggr` | 22,780 of 23,376 (97.5%) |
| Genomes with a hit, `blm` | 103 of 23,376 (0.4%) |

Both counts of `xpb` and `rad16_ggr` equal the numbers in the floor pass 2 note (26,654 and 23,658).

Files (folder `analysis/pathway_census/results/search/dna_repair_merged_v2/`):

| File | sha256 |
|---|---|
| `candidates.sha256` (sha256 of the 24 chunk files) | `083db2df0f7dcf268be77bcfd441a5a5bcf8d1c02efcd40c144f5ba03772637b` |
| `search_hits_per_step.PROVISIONAL.tsv` (rows, genomes, share per step; used by all later notes) | `a0a22f550acb5da8d936fab043a1a114464c8bddd3d1d579ae57608ed62d0a98` |
| `rows_per_step.tsv` | `aaf800a6d14c98d291b358cdac812f127963fb026f6a9e32a92b7d8c99bacb66` |

The chunk files are not committed (38 MB). The two small tables, `merge_summary.json` and `step_pairs_shared_proteins.PROVISIONAL.tsv` are committed.

## 3. Shared proteins between steps in the merged set (MEASURED)

`step_pairs_shared_proteins.PROVISIONAL.tsv` lists 47 step pairs with at least 1 shared protein. The pairs with more than 1,000 shared proteins:

| Pair | Shared proteins | Rows of the first | Rows of the second |
|---|---|---|---|
| `chek2`, `dun1` | 23,948 | 135,406 | 48,424 |
| `rad54`, `rdh54` | 22,176 | 22,420 | 38,256 |
| `mlh1`, `mlh3` | 22,078 | 22,571 | 55,482 |
| `mlh3`, `pms2` | 18,315 | 55,482 | 23,790 |
| `rad52`, `rad59` | 11,515 | 22,321 | 16,267 |
| `fbh1`, `srs2` | 11,020 | 12,865 | 21,359 |
| `cpd_photolyase`, `cry_dash` | 10,373 | 19,846 | 23,295 |
| `mlh2`, `mlh3` | 8,319 | 16,600 | 55,482 |
| `mlh2`, `pms2` | 7,610 | 16,600 | 23,790 |
| `rad55`, `rad57` | 4,770 | 29,243 | 16,624 |
| `dmc1`, `rad55` | 3,825 | 10,899 | 29,243 |
| `msh3`, `msh6` | 1,006 | 23,594 | 21,599 |

Effect of the new floors (MEASURED): `rad16_ggr` shares 7 proteins with `rad5`, 0 with `rad54` and 0 with `rdh54`. `xpb` shares at most 2 proteins with any step (`msh2`, `csa`). `blm` shares none.
