---
title: "DNA repair placement: the 18 trees rebuilt from the fixed extraction"
subtitle: "PROVISIONAL. Leaves, clusters, alignments and trees come from the sequences the search scored. 50 NNI replicates per tree. 8 labels or flags change, among them rdh54."
date: 2026-11-28
author: "Stajich Lab (curation agent, branch pathway-census-dnarepair)"
---

::: {.callout-important}
## Status and limits

- All results are PROVISIONAL. Labels: MEASURED = read from a file or log named here; PROPOSED = a choice; UNVERIFIED = not checked.
- Method as before: one domain per protein, mmseqs2 at 0.5 identity and coverage 0.8, step-stratified representatives (cap = max(300, 100 x steps); `snf2` 445, `udg` 265, `mgmt_atl` 202 because the clusters are fewer than the cap), mafft, clipkit `gappy -g 0.9`, raxml-ng LG+G4 (`pars{2}`, seed 1), no outgroup, no decoy, epa-ng `--filter-acc-lwr 0.999 --filter-max 10000`, `upo_place assign`, `assign_steps`. **Bootstrap: 50 NNI replicates per tree** (`--bootstrap --opt-topology nni`, 10 tasks of 5).
- Old trees are kept: `results/step5/dna_repair/` (first run, seqdb sequences) and `results/step5/dna_repair_v2/` (first trees, fixed extraction). New: `results/step5/dna_repair_v3/`. The tables below compare the first trees with the fixed extraction ("old", `dna_repair_v2`) to the rebuilt trees ("new").
- The label rule is the accepted one: `target` if the target holds at most 90% of the leaves, exists in at least 80% of the 50 NNI trees, and at least 50% of its proteins are exclusive to the step. A median Jaccard below 0.5 gives the flag.
- A target is a tree region. It is not an ortholog set.
:::

## 1. What was run (MEASURED)

- Inputs: `domains.faa` of `dna_repair_v2` (extracted from the protein files the search used; 1,120,310 domains, 0 failures). Copied to `dna_repair_v3/<tree>/`.
- Prepare jobs: 18 (4 CPUs each), at most 10 at a time. Sum of the prepare jobs 17.1 h of 4 CPUs (first trees: 18.5 h). The jobs waited on `AssocGrpCpuLimit` for long periods; the account CPU limit was full of other jobs. The run took about 5.8 h from the first submission (21:57 on 2026-11-27) to the last stability file (about 03:45 on 2026-11-28).
- The `hhgpd` raxml-ng run died with a segmentation fault in the first prepare job (job 32519714). The same job run again (job 32531450) finished (2,498 s). I did not find the cause (UNVERIFIED).
- The placement of `hhgpd` was run in my 4-CPU session job, not as a SLURM job, because the pending job did not start for 40 minutes (`AssocGrpCpuLimit`). It used the same script (`step5_place_joint.sbatch`). All other placements ran as SLURM jobs (8 CPUs, 16 GB).
- Total leaves: 6,063 (first trees 6,026). 1,120,310 domains placed.

## 2. Trees, sizes, timings (MEASURED, `dna_repair_v3/tree_timing.PROVISIONAL.tsv`)

The clusters at 0.5 identity change with the correct sequences (for example `muts` 708 to 504, `snf2` 658 to 445, `chek` 1,858 to 1,007).

| Tree | Clusters at 0.5 old | new | Leaves old | new | Trim columns old | new | Gaps new | Prepare job new | Placement new (8 CPUs) | NNI task time (5 replicates) |
|---|---|---|---|---|---|---|---|---|---|---|
| mutl | 1694 | 1523 | 407 | 407 | 1000 | 981 | 57.2% | 1 h 07 min | 00:13:36 | 427-505 s |
| muts | 708 | 504 | 410 | 412 | 1382 | 1519 | 45.8% | 1 h 37 min | 00:26:06 | 570-654 s |
| reca | 1468 | 1308 | 411 | 411 | 489 | 449 | 56.1% | 32 min 03 s | 00:05:43 | 210-271 s |
| rad52 | 711 | 680 | 306 | 306 | 561 | 595 | 59.5% | 27 min 51 s | 00:02:55 | 189-221 s |
| snf2 | 658 | 445 | 513 | 458 | 1329 | 1427 | 55.9% | 1 h 47 min | 00:28:39 | 627-724 s |
| uvrd | 628 | 556 | 303 | 303 | 848 | 883 | 58.2% | 38 min 33 s | 00:04:04 | 289-389 s |
| sf2hel | 679 | 465 | 413 | 413 | 1245 | 1197 | 64.6% | 1 h 25 min | 00:15:35 | 640-777 s |
| photolyase | 498 | 399 | 310 | 310 | 850 | 843 | 53.4% | 35 min 51 s | 00:07:19 | 268-338 s |
| xpg_nuc | 588 | 437 | 308 | 309 | 1084 | 1216 | 63.6% | 51 min 06 s | 00:11:53 | 377-485 s |
| ercc4 | 831 | 695 | 310 | 310 | 1186 | 1223 | 61.6% | 50 min 47 s | 00:12:44 | 371-506 s |
| hhgpd | 870 | 655 | 411 | 409 | 618 | 675 | 59.1% | 41 min 38 s | 00:00:00 | 274-332 s |
| udg | 374 | 265 | 304 | 269 | 481 | 479 | 53.8% | 20 min 05 s | 00:02:49 | 137-175 s |
| ligase | 415 | 302 | 307 | 307 | 1208 | 1244 | 38.9% | 59 min 48 s | 00:10:23 | 313-358 s |
| ku | 1221 | 1085 | 309 | 309 | 974 | 995 | 50.1% | 42 min 01 s | 00:08:14 | 319-357 s |
| yfam | 952 | 762 | 306 | 306 | 949 | 997 | 59.9% | 43 min 40 s | 00:09:55 | 289-415 s |
| chek | 1858 | 1007 | 307 | 307 | 821 | 801 | 52.8% | 36 min 01 s | 00:16:55 | 224-280 s |
| pikk | 1234 | 1204 | 309 | 309 | 3530 | 3528 | 52.3% | 3 h 02 min | 00:47:51 | 774-1212 s |
| mgmt_atl | 229 | 202 | 235 | 208 | 264 | 261 | 48.7% | 6 min 29 s | 00:01:06 | 58-77 s |

Placement MaxRSS 0.4 to 4.4 GB. Bootstrap tasks used 1 CPU each.

## 3. Before and after, per step (MEASURED, `dna_repair_v3/before_after_rebuild.PROVISIONAL.tsv`)

Rows = proteins with a row of the step. "In target" = rows placed in the target of the step. Genomes = genomes with a protein in the target. "NNI trees with target" = bootstrap trees where the default rule gives a target. TBE = support of the target edge in the new best tree.

| Tree | Step | Rows | In target old | In target new | Genomes old | Genomes new | Target / tree leaves old | Target / tree leaves new | Exclusive new | NNI trees with target old | NNI new | TBE new | Label old | Label new |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| mutl | mlh1 | 22,571 | 22,571 | 22,571 | 21,959 | 21,959 | 65 / 407 | 107 / 407 | 22,571 | 50/50 | 50/50 | 1.00 | target | target |
| mutl | mlh2 | 16,600 | 8,127 | 8,403 | 7,947 | 8,190 | 91 / 407 | 107 / 407 | 8,403 | 50/50 | 50/50 | 0.88 | target | target |
| mutl | mlh3 | 55,482 | 12,373 | 12,370 | 12,029 | 12,026 | 155 / 407 | 92 / 407 | 12,370 | 48/50 | 50/50 | 0.89 | target | target |
| mutl | pms2 | 23,790 | 23,789 | 23,760 | 22,547 | 22,546 | 96 / 407 | 101 / 407 | 23,760 | 50/50 | 47/50 | 0.94 | target | target |
| muts | msh1 | 19,023 | 19,023 | 19,023 | 18,594 | 18,594 | 100 / 410 | 114 / 412 | 19,023 | 50/50 | 50/50 | 1.00 | target | target |
| muts | msh2 | 23,313 | 23,313 | 23,313 | 22,594 | 22,594 | 179 / 410 | 95 / 412 | 23,313 | 50/50 | 50/50 | 1.00 | target (flag) | target |
| muts | msh3 | 23,594 | 22,562 | 22,562 | 22,053 | 22,053 | 93 / 410 | 165 / 412 | 22,562 | 49/50 | 50/50 | 1.00 | target | target |
| muts | msh6 | 21,599 | 21,599 | 21,596 | 21,095 | 21,092 | 38 / 410 | 38 / 412 | 21,596 | 50/50 | 50/50 | 1.00 | target | target |
| reca | dmc1 | 10,899 | 10,881 | 10,016 | 10,421 | 9,613 | 4 / 411 | 7 / 411 | 10,016 | 49/50 | 48/50 | 0.98 | target | target |
| reca | rad51 | 20,065 | 18,538 | 16,811 | 18,092 | 16,380 | 6 / 411 | 6 / 411 | 16,811 | 49/50 | 50/50 | 1.00 | target | target |
| reca | rad55 | 29,243 | 18,203 | 18,404 | 17,196 | 17,370 | 229 / 411 | 167 / 411 | 18,404 | 45/50 | 47/50 | 0.88 | target | target |
| reca | rad57 | 16,624 | 16,624 | 16,624 | 16,189 | 16,189 | 170 / 411 | 225 / 411 | 16,624 | 43/50 | 40/50 | 0.90 | target | target |
| rad52 | rad52 | 22,321 | 22,321 | 22,321 | 21,565 | 21,565 | 305 / 306 | 305 / 306 | 19,478 | 50/50 | 50/50 |  | family present | family present |
| rad52 | rad59 | 16,267 | 7,191 | 6,940 | 6,827 | 6,582 | 192 / 306 | 173 / 306 | 0 | 50/50 | 50/50 | 0.72 | family present | family present |
| snf2 | csb | 18,346 | 18,346 | 17,026 | 17,931 | 16,625 | 31 / 513 | 32 / 458 | 17,026 | 50/50 | 50/50 | 1.00 | target | target |
| snf2 | rad16_ggr | 23,658 | 23,651 | 23,651 | 22,779 | 22,779 | 91 / 513 | 140 / 458 | 23,651 | 50/50 | 50/50 | 0.98 | target | target |
| snf2 | rad5 | 21,237 | 21,237 | 21,237 | 20,711 | 20,711 | 125 / 513 | 149 / 458 | 21,237 | 50/50 | 48/50 | 0.99 | target | target |
| snf2 | rad54 | 22,420 | 22,420 | 22,420 | 21,919 | 21,919 | 14 / 513 | 15 / 458 | 22,420 | 50/50 | 50/50 | 0.99 | target | target |
| snf2 | rdh54 | 38,256 | 15,934 | 15,933 | 15,424 | 15,423 | 108 / 513 | 122 / 458 | 15,933 | 41/50 | 32/50 | 0.93 | target | family present |
| uvrd | fbh1 | 12,865 | 1,929 | 1,815 | 1,764 | 1,678 | 159 / 303 | 130 / 303 | 62 | 50/50 | 50/50 | 0.88 | family present | family present |
| uvrd | srs2 | 21,359 | 21,359 | 21,359 | 20,619 | 20,619 | 302 / 303 | 302 / 303 | 21,243 | 50/50 | 50/50 |  | family present | family present |
| sf2hel | blm | 103 | 100 | 101 | 100 | 101 | 37 / 413 | 14 / 413 | 101 | 50/50 | 50/50 | 1.00 | target | target |
| sf2hel | fancm | 22,700 | 22,700 | 22,698 | 21,991 | 21,989 | 136 / 413 | 189 / 413 | 22,698 | 50/50 | 38/50 | 0.96 | target | family present |
| sf2hel | xpb | 26,654 | 26,653 | 26,653 | 23,061 | 23,061 | 141 / 413 | 206 / 413 | 26,653 | 50/50 | 50/50 | 0.98 | target | target |
| sf2hel | xpd | 20,286 | 18,412 | 19,646 | 18,058 | 19,251 | 17 / 413 | 4 / 413 | 19,646 | 50/50 | 50/50 | 1.00 | target (flag) | target |
| photolyase | cpd_photolyase | 19,846 | 19,846 | 19,846 | 16,613 | 16,613 | 159 / 310 | 114 / 310 | 19,846 | 50/50 | 48/50 | 0.92 | target | target |
| photolyase | cry_dash | 23,295 | 11,792 | 11,791 | 10,999 | 10,998 | 96 / 310 | 144 / 310 | 11,791 | 50/50 | 47/50 | 0.98 | target | target |
| photolyase | photolyase_64 | 10,617 | 10,617 | 10,604 | 10,334 | 10,323 | 55 / 310 | 52 / 310 | 10,604 | 50/50 | 50/50 | 1.00 | target | target |
| xpg_nuc | exo1 | 24,354 | 24,353 | 24,354 | 22,124 | 22,124 | 196 / 308 | 150 / 309 | 24,354 | 50/50 | 49/50 | 0.99 | target | target |
| xpg_nuc | fen1 | 22,938 | 20,708 | 22,148 | 20,190 | 21,534 | 9 / 308 | 9 / 309 | 22,148 | 50/50 | 50/50 | 1.00 | target | target |
| xpg_nuc | xpg | 23,408 | 23,349 | 23,401 | 22,524 | 22,573 | 103 / 308 | 150 / 309 | 23,401 | 50/50 | 45/50 | 0.99 | target | target |
| ercc4 | ercc1 | 21,748 | 21,627 | 21,698 | 20,960 | 21,038 | 84 / 310 | 103 / 310 | 21,698 | 49/50 | 48/50 | 0.98 | target | target |
| ercc4 | mus81 | 14,431 | 14,431 | 14,008 | 14,139 | 13,725 | 140 / 310 | 104 / 310 | 14,008 | 49/50 | 44/50 | 0.94 | target | target |
| ercc4 | xpf | 22,646 | 22,646 | 22,315 | 21,920 | 21,595 | 86 / 310 | 103 / 310 | 22,315 | 47/50 | 45/50 | 0.97 | target | target |
| hhgpd | alka | 21,829 | 21,829 | 21,758 | 20,939 | 20,869 | 128 / 411 | 107 / 409 | 21,758 | 50/50 | 50/50 | 1.00 | target | target |
| hhgpd | mutyh | 3,162 | 3,162 | 3,162 | 3,059 | 3,059 | 130 / 411 | 88 / 409 | 3,162 | 50/50 | 50/50 | 1.00 | target | target |
| hhgpd | nthl1 | 23,925 | 23,925 | 23,913 | 21,514 | 21,503 | 79 / 411 | 108 / 409 | 23,913 | 48/50 | 48/50 | 0.98 | target | target |
| hhgpd | ogg1 | 20,312 | 20,312 | 20,302 | 19,771 | 19,762 | 73 / 411 | 106 / 409 | 20,302 | 50/50 | 46/50 | 0.96 | target | target |
| udg | tdg | 15,618 | 15,618 | 15,618 | 14,802 | 14,802 | 270 / 304 | 242 / 269 | 15,618 | 50/50 | 50/50 | 0.71 | target | target |
| udg | ung | 21,635 | 21,635 | 21,631 | 20,795 | 20,791 | 52 / 304 | 38 / 269 | 18,545 | 50/50 | 50/50 | 1.00 | target | target |
| ligase | lig1 | 22,369 | 22,369 | 22,177 | 21,806 | 21,622 | 45 / 307 | 11 / 307 | 21,803 | 50/50 | 50/50 | 1.00 | target | target |
| ligase | lig4 | 22,151 | 22,151 | 22,151 | 21,547 | 21,547 | 296 / 307 | 297 / 307 | 22,151 | 50/50 | 50/50 | 0.95 | family present | family present |
| ku | ku70 | 22,776 | 22,776 | 22,776 | 22,100 | 22,100 | 172 / 309 | 158 / 309 | 22,716 | 50/50 | 50/50 | 0.99 | target | target |
| ku | ku80 | 22,597 | 22,596 | 22,597 | 21,750 | 21,751 | 157 / 309 | 155 / 309 | 22,521 | 50/50 | 50/50 | 0.99 | target | target |
| yfam | polh | 23,783 | 23,783 | 23,778 | 22,177 | 22,173 | 136 / 306 | 111 / 306 | 23,778 | 50/50 | 50/50 | 1.00 | target | target |
| yfam | polk | 16,767 | 16,767 | 16,767 | 16,228 | 16,228 | 60 / 306 | 84 / 306 | 16,767 | 50/50 | 43/50 | 0.93 | target | target |
| yfam | rev1 | 22,638 | 22,638 | 22,602 | 22,002 | 21,969 | 110 / 306 | 111 / 306 | 22,602 | 50/50 | 47/50 | 0.97 | target | target |
| chek | chek1 | 20,335 | 20,335 | 20,335 | 19,689 | 19,689 | 222 / 307 | 153 / 307 | 20,335 | 50/50 | 38/50 | 0.92 | target | family present |
| chek | chek2 | 135,406 | no clade (references not isolated) | no clade (references not isolated) |  |  | - / 307 | - / 307 |  | 0/50 | 25/50 |  | family present | family present |
| chek | dun1 | 48,424 | 5,555 | 5,574 | 5,334 | 5,353 | 17 / 307 | 28 / 307 | 5,574 | 50/50 | 50/50 | 0.61 | target | target (flag) |
| pikk | atm | 22,243 | 22,243 | 22,243 | 21,493 | 21,493 | 200 / 309 | 192 / 309 | 22,238 | 49/50 | 50/50 | 0.94 | target | target |
| pikk | atr | 21,771 | 21,771 | 21,771 | 21,178 | 21,178 | 157 / 309 | 156 / 309 | 18,842 | 49/50 | 50/50 | 1.00 | target | target |
| mgmt_atl | atl | 14,170 | 14,170 | 14,170 | 13,822 | 13,822 | 97 / 235 | 81 / 208 | 14,155 | 50/50 | 50/50 | 0.80 | family present | target |
| mgmt_atl | mgmt | 4,187 | 4,187 | 4,187 | 4,032 | 4,032 | 232 / 235 | 149 / 208 | 3,034 | 50/50 | 50/50 | 0.93 | family present | target |

Totals over the 53 steps with a clade in both runs: rows in the target 957,047 old, 954,930 new (-2,117, -0.22%); genomes with a protein in the target, summed over steps, 917,306 old and 915,175 new.

## 4. Label changes under the accepted rule (MEASURED; the rule was not changed)

| Step | Old | New | Reason |
|---|---|---|---|
| rdh54 (priority) | target (target in 41/50 trees) | **family present** | the target exists in 32 of 50 NNI trees (64%), below 80%. Rows in target 15,933 of 38,256 (41.6%) as before; the target has 122 of 458 leaves (before 108 of 513) |
| fancm | target | **family present** | target in 38 of 50 trees (76%) |
| chek1 | target | **family present** | target in 38 of 50 trees (76%) |
| atl | family present (D) | **target** | exclusive proteins 14,155 of 14,170 (before 96): the target of the rebuilt tree (81 of 208 leaves) does not lie inside the target of `mgmt` (149 leaves) |
| mgmt | family present (target > 90% of leaves) | **target** | target 149 of 208 leaves (71.6%); 3,034 of 4,187 rows (72.5%) are exclusive |
| msh2 | target, flag | target, no flag | median Jaccard 1.00 (was 0.38); TBE 1.00 (was 0.56) |
| xpd | target, flag | target, no flag | median Jaccard 1.00 (was 0.26); TBE 1.00 (was 0.33); the target has 4 leaves |
| dun1 | target, no flag | target, **flag** | median Jaccard 0.25 (was 1.00); target of 28 leaves exists in 50 of 50 trees; TBE 0.61 |

Counts after the rebuild (54 steps): 45 `target` (1 with the flag: dun1), 9 `family present`: rad52, srs2, lig4, chek2, rad59, fbh1 (as before), and rdh54, fancm, chek1 (new). Before: 46 target (2 flagged), 8 family present. Steps that keep their label: 46 of 54.


## 5. The seven priority steps (MEASURED)

| Step | Rows | In target new (old) | Genomes with a protein in target new (old) | NNI trees with target new (old) | Exclusive new | Label new (old) |
|---|---|---|---|---|---|---|
| rdh54 | 38,256 | 15,933 (15,934) | 15,423 (15,424) | 32/50 (41/50) | 15,933 | family present (target) |
| mlh3 | 55,482 | 12,370 (12,373) | 12,026 (12,029) | 50/50 (48/50) | 12,370 | target (target) |
| mlh2 | 16,600 | 8,403 (8,127) | 8,190 (7,947) | 50/50 (50/50) | 8,403 | target (target) |
| cry_dash | 23,295 | 11,791 (11,792) | 10,998 (10,999) | 47/50 (50/50) | 11,791 | target (target) |
| dun1 | 48,424 | 5,574 (5,555) | 5,353 (5,334) | 50/50 (50/50) | 5,574 | target, flag (target) |
| fbh1 | 12,865 | 1,815 (1,929) | 1,678 (1,764) | 50/50 (50/50) | 62 | family present (family present) |
| rad59 | 16,267 | 6,940 (7,191) | 6,582 (6,827) | 50/50 (50/50) | 0 | family present (family present) |

`rdh54` still places 41.6% of its rows in a target region of the rebuilt tree; the target is not stable across replicates (64%), so by the rule it is "family present". `fbh1` has 62 proteins exclusive to its target (before 0); that is 3.4% of its target rows, so the label stays. `rad59`: 0 exclusive.

## 6. Not done here

- No second rebuild with other seeds; no rarefaction.
- No reading of the 8 changed labels beyond the table. UNVERIFIED why `rdh54`, `fancm` and `chek1` became less stable: the rebuilt trees have other leaves (the representatives are drawn from other clusters).
- The unchanged parts: references, HMMs, floors, candidate set.
