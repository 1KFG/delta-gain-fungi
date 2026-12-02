---
title: "DNA repair and DNA damage sensing census, steps 3 and 4: full BFD search"
subtitle: "PROVISIONAL. 81 step HMMs on 23,376 genomes (244,453,517 proteins): 1,834,738 search hits. No placement, no step calls."
date: 2026-11-26
author: "Stajich Lab (curation agent, branch pathway-census-dnarepair)"
---

::: {.callout-important}
## Status and limits

- All results are PROVISIONAL. The 8 pathway files have `verified: false`. No reference has `verified: true` (0 of 223). The floors were signed off by the owner as PROVISIONAL on 2026-11-26.
- **A row is a search hit, not a step call.** A hit is a protein that scores at or above the rule floor of one step HMM. No tree placement was run. Paralogs hit each other's HMMs (section 5), so a count of hits is not a count of genes of that step.
- **12 steps are "search hit only"** by the owner's decision 5: their floors are below 50 bits (16.1 to 49.8). Their counts are reported and must not be read as presence of the step.
- **No absence here is a loss.** A genome with no hit can lack the gene, have a missed gene model, or have a gene that scores below a floor set by two yeast references. 56 of 81 steps have Ascomycota references only. No tblastn absence check was run.
- Several floors are too high for the family: `blm` has a hit in 0.4% of genomes and `xpb` in 25.9% (section 4). These are artefacts of the leave-one-out floor, not biology.
- The search covers the genome table of 2026-11-20 with a 6-row alias table for genomes whose protein files were rewritten later (section 2).
- Labels: MEASURED is read from a file named in the text. PROPOSED is a choice or a value. UNVERIFIED is not checked.
:::

## 1. What was run (MEASURED)

| Item | Value |
|---|---|
| Steps | 81 active steps of 8 pathway files, one merged search (81 distinct step ids). 11 steps are parked and were not searched. |
| Cutoffs | `results/step3/dna_repair_all/min_scores.combined.PROVISIONAL.tsv`, 81 rows, sha256 `34d508ccc42f02af629991f7a5fd3606c06d973dd3817684d0081269bc6676f3` (checked before use). No override, no `--scale`. |
| Step 3 (timing) | Job 32484269, partition `intel`, 16 CPUs, 200 genomes: 17 min 28 s elapsed, 1,034.3 s script time (999.3 s in 81 hmmsearch runs), MaxRSS 4.5 GB, 15,602 rows. Record: `results/step3/dna_repair_all/RUN.md`. |
| Step 4 (full search) | Array job 32484448, 24 chunks of 1,000 genomes, at most 6 at once, 16 CPUs each, partition `intel`. All 24 COMPLETED. 1 h 18 min to 1 h 26 min per full chunk. Wall time 5 h 33 min (09:05:00 to 14:37:51). Sum of script time 114,521 s (31.8 h). Highest MaxRSS 8.9 GB. Record: `results/search/dna_repair_full/RUN.md`. |
| Tools | `bin/search_chunk.py`, `bin/make_chunks.py`, `slurm/search_chunk.sbatch`: unchanged. New: `slurm/search_chunk_array_wrapper.sbatch` (sets the chunk id from the array task id), `curation_scripts/dna_repair/step4_summary.py` (adapted from the melanin summary script). |

Deviations from the instruction, with reasons:

- **Chunk size 1,000 (24 chunks), not 4,000 (6 chunks).** The timing run projects 5.7 h for a 4,000-genome chunk. With at most 6 jobs at once the wall time is the same, each job is 1.3 to 1.4 h, and a failed job costs less. The genome set is identical to the 4,000-genome manifest (diff of the sorted lists: 0 lines).
- **Partition `intel`, not `short`.** At submission a job of the same user was pending on `short` with AssocGrpMemLimit, and `short` has a 2 h limit.
- **Memory 32 GB for tasks 4 to 23** (64 GB for tasks 0 to 3). The pending tasks were held by the user's memory limit on `intel` while the ROS and metal search ran. The running tasks used 5.9 GB, so the request of the pending tasks was lowered.

## 2. Checks (MEASURED, `results/search/dna_repair_full/summary.txt`)

| Check | Result |
|---|---|
| Genomes searched | 23,376 of 23,376 genomes with proteins; 0 missing, 0 extra |
| A genome searched twice | 0 duplicates |
| Status | all 23,376 `searched` |
| Proteins searched | 244,453,517 |
| Bad id prefixes before the alias | 44,668 proteins in 6 genomes (every protein of each genome) |
| Bad id prefixes after the alias | **0 proteins in 0 genomes** |
| Candidate rows that map to no genome after the alias | 0 |

The alias table is `results/manifests/prefix_aliases.6rows.tsv`, a copy of the 6-row file of the ROS and metal search worktree (`prefix_aliases.ros_metal.tsv`, sha256 equal). It holds the 5 owner rows of the shared `prefix_aliases.tsv` and one more row: F3547434 (*Arxiozyma pintolopesii*), whose 4,968 proteins carry the prefix F201F649. I did not edit the shared alias file or the corrected genome table. That the sixth genome's protein file was rewritten on 2026-11-26 is the other agent's finding; I did not check the file date.

## 3. Totals (MEASURED)

- **1,834,738 rows; 1,696,293 unique proteins; 23,300 of 23,376 genomes (99.7%) have at least one row.**
- The projection from the 200-genome chunk was 1,823,562 rows. Ratio 1.006. 80 steps have a projection above 0. For 78 of them the ratio is 0.81 to 1.11. The other two are `mutyh` 1.42 (3,162 rows against 2,221) and `blm` 0.29 (103 against 351). `mpg` had 0 rows in the timing chunk and has 23 here.
- 1,565,125 proteins hit one step, 123,891 hit two, 7,277 hit three.

| Pathway file | Steps | Rows | Unique proteins | Genomes with a row |
|---|---|---|---|---|
| `dna_repair_ber` | 12 | 222,394 | 222,366 | 23,154 |
| `dna_repair_ner` | 12 | 267,812 | 267,808 | 23,228 |
| `dna_repair_uv_direct` | 7 | 98,621 | 88,106 | 21,898 |
| `dna_repair_mmr` | 9 | 230,326 | 179,755 | 23,125 |
| `dna_repair_hr` | 15 | 291,796 | 238,490 | 23,213 |
| `dna_repair_nhej` | 4 | 104,967 | 104,967 | 22,725 |
| `dna_repair_tls` | 8 | 187,832 | 187,832 | 23,123 |
| `dna_damage_sensing_checkpoint` | 14 | 430,990 | 407,041 | 23,168 |

## 4. Per step (MEASURED, `results/search/dna_repair_full/summary/candidates_per_step.tsv`)

Columns. **Floor**: rule `min_score`. **Rows**: (protein, step) hits. **Genomes**: genomes with at least one hit, and the share of 23,376. **Rows per genome**: mean over genomes with a hit. **Median score**. **Below 2x floor**: rows with a score below twice the floor. **Ratio**: rows against the projection from the timing chunk. **Flags**: "search hit only" = floor below 50 bits; "nearly every genome" = a hit in at least 95% of genomes. Sorted by rows.

| Step | File | Floor | Rows | Genomes | Share | Rows per genome | Median score | Below 2x floor | Ratio | Flags |
|---|---|---|---|---|---|---|---|---|---|---|
| `chek2` | sensing | 220.5 | 135,406 | 23,065 | 98.7% | 5.87 | 251.8 | 116,564 | 1.04 | nearly every genome |
| `mlh3` | MMR | 83.5 | 55,482 | 22,823 | 97.6% | 2.43 | 102.4 | 51,833 | 1.02 | nearly every genome |
| `dun1` | sensing | 155.1 | 48,424 | 22,487 | 96.2% | 2.15 | 183.0 | 42,914 | 1.04 | nearly every genome |
| `rev7` | TLS | 22.5 | 43,722 | 22,695 | 97.1% | 1.93 | 45.7 | 21,051 | 1.0 | search hit only; nearly every genome |
| `csa` | NER | 46.6 | 43,210 | 20,834 | 89.1% | 2.07 | 60.2 | 24,872 | 1.02 | search hit only |
| `xpc` | NER | 98.5 | 40,100 | 22,893 | 97.9% | 1.75 | 385.0 | 1,005 | 0.99 | nearly every genome |
| `rdh54` | HR | 366.5 | 38,256 | 22,379 | 95.7% | 1.71 | 492.2 | 35,765 | 0.96 | nearly every genome |
| `polx` | NHEJ | 25.0 | 37,443 | 19,964 | 85.4% | 1.88 | 106.6 | 2,356 | 1.03 | search hit only |
| `rad55` | HR | 16.1 | 29,243 | 19,040 | 81.5% | 1.54 | 29.5 | 15,347 | 1.04 | search hit only |
| `tdp1` | BER | 30.2 | 27,735 | 20,120 | 86.1% | 1.38 | 141.2 | 7,888 | 1.05 | search hit only |
| `exo1` | MMR | 264.9 | 24,354 | 22,124 | 94.6% | 1.1 | 378.5 | 22,006 | 0.97 |  |
| `nthl1` | BER | 202.4 | 23,925 | 21,514 | 92.0% | 1.11 | 348.5 | 18,292 | 0.94 |  |
| `pms2` | MMR | 205.5 | 23,790 | 22,547 | 96.5% | 1.06 | 407.4 | 13,512 | 0.98 | nearly every genome |
| `polh` | TLS | 105.2 | 23,783 | 22,177 | 94.9% | 1.07 | 331.0 | 4,950 | 0.97 |  |
| `msh3` | MMR | 533.9 | 23,594 | 22,167 | 94.8% | 1.06 | 1240.8 | 9,000 | 0.99 |  |
| `rad1` | sensing | 18.3 | 23,473 | 22,644 | 96.9% | 1.04 | 135.8 | 273 | 0.98 | search hit only; nearly every genome |
| `xpg` | NER | 248.8 | 23,408 | 22,580 | 96.6% | 1.04 | 446.6 | 20,475 | 1.01 | nearly every genome |
| `msh2` | MMR | 581.8 | 23,313 | 22,594 | 96.7% | 1.03 | 1462.3 | 7,080 | 0.98 | nearly every genome |
| `cry_dash` | UV | 123.7 | 23,295 | 14,276 | 61.1% | 1.63 | 177.2 | 11,878 | 0.94 |  |
| `fen1` | BER | 488.7 | 22,938 | 22,287 | 95.3% | 1.03 | 653.1 | 22,938 | 0.99 | nearly every genome |
| `timeless` | sensing | 123.1 | 22,931 | 22,211 | 95.0% | 1.03 | 493.4 | 2,456 | 1.04 | nearly every genome |
| `ku70` | NHEJ | 165.5 | 22,776 | 22,100 | 94.5% | 1.03 | 749.1 | 3,903 | 1.03 |  |
| `xpa` | NER | 159.7 | 22,723 | 22,112 | 94.6% | 1.03 | 247.0 | 20,264 | 1.02 |  |
| `rad6` | TLS | 275.1 | 22,714 | 21,876 | 93.6% | 1.04 | 323.9 | 22,714 | 0.92 |  |
| `fancm` | HR | 457.7 | 22,700 | 21,991 | 94.1% | 1.03 | 969.7 | 8,353 | 1.02 |  |
| `rad17` | sensing | 49.8 | 22,697 | 21,932 | 93.8% | 1.03 | 112.3 | 5,369 | 1.0 | search hit only |
| `xpf` | NER | 396.5 | 22,646 | 21,920 | 93.8% | 1.03 | 1238.0 | 3,777 | 1.0 |  |
| `rev1` | TLS | 226.7 | 22,638 | 22,002 | 94.1% | 1.03 | 388.5 | 18,864 | 1.01 |  |
| `ku80` | NHEJ | 100.2 | 22,597 | 21,751 | 93.0% | 1.04 | 795.9 | 3,848 | 0.99 |  |
| `mlh1` | MMR | 337.9 | 22,571 | 21,959 | 93.9% | 1.03 | 519.6 | 19,732 | 0.99 |  |
| `rad23` | NER | 158.7 | 22,487 | 21,850 | 93.5% | 1.03 | 280.5 | 15,882 | 1.03 |  |
| `tipin` | sensing | 37.0 | 22,442 | 21,743 | 93.0% | 1.03 | 87.3 | 5,738 | 1.05 | search hit only |
| `rad54` | HR | 929.3 | 22,420 | 21,919 | 93.8% | 1.02 | 1306.2 | 22,420 | 0.99 |  |
| `lig1` | BER | 727.0 | 22,369 | 21,806 | 93.3% | 1.03 | 879.3 | 21,948 | 0.99 |  |
| `rad52` | HR | 242.4 | 22,321 | 21,565 | 92.2% | 1.04 | 435.8 | 15,720 | 0.99 |  |
| `atm` | sensing | 627.9 | 22,243 | 21,493 | 91.9% | 1.03 | 1933.9 | 7,548 | 0.99 |  |
| `mre11` | HR | 612.1 | 22,179 | 21,618 | 92.5% | 1.03 | 889.4 | 22,179 | 1.01 |  |
| `lig4` | NHEJ | 482.7 | 22,151 | 21,547 | 92.2% | 1.03 | 1013.6 | 7,866 | 1.04 |  |
| `apex2` | BER | 120.6 | 22,122 | 21,423 | 91.6% | 1.03 | 268.1 | 5,289 | 0.96 |  |
| `rad50` | HR | 689.1 | 22,064 | 21,577 | 92.3% | 1.02 | 1075.3 | 19,790 | 1.0 |  |
| `topbp1` | sensing | 31.3 | 21,845 | 20,853 | 89.2% | 1.05 | 87.2 | 3,260 | 0.99 | search hit only |
| `alka` | BER | 47.4 | 21,829 | 20,939 | 89.6% | 1.04 | 142.4 | 1,276 | 1.03 | search hit only |
| `atr` | sensing | 887.7 | 21,771 | 21,178 | 90.6% | 1.03 | 2144.0 | 7,843 | 0.99 |  |
| `ercc1` | NER | 78.8 | 21,748 | 21,078 | 90.2% | 1.03 | 320.5 | 2,743 | 0.99 |  |
| `ung` | BER | 277.7 | 21,635 | 20,795 | 89.0% | 1.04 | 367.8 | 20,029 | 1.03 |  |
| `rev3` | TLS | 958.3 | 21,621 | 21,130 | 90.4% | 1.02 | 1880.1 | 13,623 | 1.01 |  |
| `msh6` | MMR | 890.8 | 21,599 | 21,095 | 90.2% | 1.02 | 1257.0 | 20,016 | 0.99 |  |
| `srs2` | HR | 223.7 | 21,359 | 20,619 | 88.2% | 1.04 | 340.3 | 17,728 | 0.95 |  |
| `rad5` | TLS | 668.2 | 21,237 | 20,711 | 88.6% | 1.03 | 1288.6 | 13,359 | 0.98 |  |
| `endo4` | BER | 316.7 | 20,726 | 20,206 | 86.4% | 1.03 | 396.0 | 19,131 | 1.0 |  |
| `rfx` | sensing | 140.2 | 20,509 | 19,875 | 85.0% | 1.03 | 321.9 | 4,133 | 1.02 |  |
| `chek1` | sensing | 251.9 | 20,335 | 19,689 | 84.2% | 1.03 | 446.6 | 17,646 | 0.97 |  |
| `ogg1` | BER | 173.3 | 20,312 | 19,771 | 84.6% | 1.03 | 287.1 | 18,041 | 1.1 |  |
| `xpd` | NER | 1275.9 | 20,286 | 19,872 | 85.0% | 1.02 | 1452.7 | 20,286 | 1.03 |  |
| `rpa1` | sensing | 428.9 | 20,102 | 19,525 | 83.5% | 1.03 | 643.2 | 17,986 | 1.06 |  |
| `rad51` | HR | 605.6 | 20,065 | 19,561 | 83.7% | 1.03 | 685.1 | 20,065 | 0.98 |  |
| `cpd_photolyase` | UV | 390.4 | 19,846 | 16,613 | 71.1% | 1.19 | 836.2 | 7,265 | 1.05 |  |
| `msh1` | MMR | 517.6 | 19,023 | 18,594 | 79.5% | 1.02 | 772.9 | 16,835 | 1.02 |  |
| `csb` | NER | 868.6 | 18,346 | 17,931 | 76.7% | 1.02 | 1021.5 | 16,774 | 0.98 |  |
| `rad7_ggr` | NER | 160.3 | 17,400 | 16,915 | 72.4% | 1.03 | 224.7 | 11,328 | 0.97 |  |
| `polk` | TLS | 157.4 | 16,767 | 16,228 | 69.4% | 1.03 | 249.2 | 16,702 | 1.07 |  |
| `rad57` | HR | 128.3 | 16,624 | 16,189 | 69.2% | 1.03 | 171.4 | 14,210 | 1.05 |  |
| `mlh2` | MMR | 71.2 | 16,600 | 12,656 | 54.1% | 1.31 | 78.7 | 14,176 | 0.99 |  |
| `rad59` | HR | 31.3 | 16,267 | 15,517 | 66.4% | 1.05 | 37.0 | 13,515 | 0.97 | search hit only |
| `tdg` | BER | 92.4 | 15,618 | 14,802 | 63.3% | 1.06 | 117.9 | 15,555 | 1.08 |  |
| `rad18` | TLS | 212.4 | 15,350 | 15,022 | 64.3% | 1.02 | 356.7 | 13,428 | 0.99 |  |
| `uvde` | UV | 354.2 | 14,990 | 14,314 | 61.2% | 1.05 | 719.7 | 6,609 | 1.06 |  |
| `ddb1` | sensing | 206.0 | 14,442 | 13,804 | 59.1% | 1.05 | 345.9 | 11,541 | 1.11 |  |
| `mus81` | HR | 299.9 | 14,431 | 14,139 | 60.5% | 1.02 | 422.1 | 11,210 | 0.98 |  |
| `parp` | sensing | 368.5 | 14,370 | 12,874 | 55.1% | 1.12 | 741.1 | 6,768 | 1.1 |  |
| `atl` | UV | 63.9 | 14,170 | 13,822 | 59.1% | 1.03 | 98.6 | 14,100 | 0.98 |  |
| `fbh1` | HR | 20.5 | 12,865 | 12,074 | 51.6% | 1.07 | 24.9 | 12,151 | 0.99 | search hit only |
| `alkb` | UV | 74.6 | 11,516 | 11,044 | 47.2% | 1.04 | 108.9 | 11,509 | 1.04 |  |
| `dmc1` | HR | 455.0 | 10,899 | 10,439 | 44.7% | 1.04 | 544.3 | 10,899 | 1.02 |  |
| `photolyase_64` | UV | 276.3 | 10,617 | 10,334 | 44.2% | 1.03 | 946.3 | 744 | 1.03 |  |
| `rad16_ggr` | NER | 935.9 | 9,173 | 8,848 | 37.9% | 1.04 | 1220.8 | 9,173 | 0.82 |  |
| `xpb` | NER | 1280.8 | 6,285 | 6,066 | 25.9% | 1.04 | 1517.9 | 6,285 | 0.81 |  |
| `mgmt` | UV | 78.1 | 4,187 | 4,032 | 17.2% | 1.04 | 132.2 | 2,415 | 0.92 |  |
| `mutyh` | BER | 251.2 | 3,162 | 3,059 | 13.1% | 1.03 | 307.9 | 3,097 | 1.42 |  |
| `blm` | HR | 733.4 | 103 | 103 | 0.4% | 1.0 | 760.7 | 102 | 0.29 |  |
| `mpg` | BER | 180.1 | 23 | 18 | 0.1% | 1.28 | 347.3 | 14 | n/a |  |

Reading of the counts (not findings):

- **No step has zero hits.** Two are near zero: `mpg` 23 rows in 18 genomes (0.08%) and `blm` 103 rows in 103 genomes (0.4%).
- **`blm` is a floor artefact.** RecQ helicases of the BLM type are reported across fungi, and the four references score 1,734 to 2,237 on the HMM. The floor 733.4 is the lowest leave-one-out score; the median of the 103 hits is 760.7, just above it. The floor cuts the family. UNVERIFIED how many proteins score between the best decoy (477.9) and the floor.
- **`xpb` (25.9% of genomes), `rad16_ggr` (37.9%) are likely the same artefact.** XPB is a TFIIH subunit expected in every genome (UNVERIFIED for BFD). Its floor is 1,280.8 and the median hit is 1,517.9. For `xpb` and `rad16_ggr` the ratio to the projection is 0.81 and 0.82, the lowest after `blm`.
- **Steps under 50% of genomes** (9): `alkb` 47.2%, `dmc1` 44.7%, `photolyase_64` 44.2%, `rad16_ggr` 37.9%, `xpb` 25.9%, `mgmt` 17.2%, `mutyh` 13.1%, `blm` 0.4%, `mpg` 0.08%. For `dmc1`, `photolyase_64`, `mgmt`, `mutyh` and `mpg` a patchy pattern was expected from the candidate-set note; whether the floor or the biology makes it is not known without placement and an absence check.
- **Steps with a hit in 50% to 90% of genomes** (33) include the UV set: `cpd_photolyase` 71.1%, `cry_dash` 61.1%, `uvde` 61.2%, and `polk` 69.4%, `parp` 55.1%, `ddb1` 59.1%, `atl` 59.1%, `tdg` 63.3%, `mlh2` 54.1%. These are the steps where presence can vary; the hit counts still mix paralogs (section 5).
- **12 steps have a hit in at least 95% of genomes.** 39 of 81 steps have a hit in at least 90%. For these, presence carries little signal, as the candidate-set note expected.
- **More than 1.5 rows per genome** (10 steps): `chek2` 5.87 (up to 39 in one genome), `mlh3` 2.43, `dun1` 2.15, `csa` 2.07, `rev7` 1.93, `polx` 1.88, `xpc` 1.75, `rdh54` 1.71, `cry_dash` 1.63, `rad55` 1.54. For `chek2`, `dun1`, `mlh3`, `rdh54` and `cry_dash` step 2 showed a sibling or decoy above the floor; the extra rows are expected to be other kinases, other MutL paralogs, Rad54 and CPD photolyases.

## 5. Comparison with the step 2 expectations (MEASURED, `summary/step_pairs_shared_proteins.tsv`)

Step 2 named the steps whose floor does not exclude a sibling. The search confirms each one: the same proteins are hits of both steps.

| Pair | Shared proteins | Hits of the first | Hits of the second | Step 2 expectation |
|---|---|---|---|---|
| `chek2`, `dun1` | 23,948 | 135,406 | 48,424 | DUN1 scored above the `chek2` floor; prd-4 above the `dun1` floor |
| `rad54`, `rdh54` | 22,176 | 22,420 | 38,256 | 3 Rad54 references above the `rdh54` floor |
| `mlh1`, `mlh3` | 22,078 | 22,571 | 55,482 | 2 Mlh1 references above the `mlh3` floor |
| `mlh3`, `pms2` | 18,315 | 55,482 | 23,790 | 1 Pms1 reference above the `mlh3` floor |
| `rad52`, `rad59` | 11,515 | 22,321 | 16,267 | 3 Rad52 references above the `rad59` floor |
| `fbh1`, `srs2` | 11,020 | 12,865 | 21,359 | Srs2 of *S. pombe* sets the `fbh1` floor |
| `cpd_photolyase`, `cry_dash` | 10,373 | 19,846 | 23,295 | 3 CPD photolyase references above the `cry_dash` floor |
| `mlh2`, `mlh3` | 8,319 | 16,600 | 55,482 | Mlh1 sets the `mlh2` floor |
| `mlh2`, `pms2` | 7,610 | 16,600 | 23,790 | Pms1 references at 66 to 69 against the `mlh2` floor 71.2 |
| `rad55`, `rad57` | 4,770 | 29,243 | 16,624 | not expected from the references (Rad57 references: 10.9 and no hit on `rad55`) |
| `dmc1`, `rad55` | 3,825 | 10,899 | 29,243 | not expected from the references |
| `msh3`, `msh6` | 1,006 | 23,594 | 21,599 | 1 Msh6 reference above the `msh3` floor |

- 98.9% of the `rad54` hits (22,176 of 22,420) are also `rdh54` hits, 97.8% of the `mlh1` hits are also `mlh3` hits, and 85.7% of the `fbh1` hits are also `srs2` hits. For `rdh54`, `mlh3`, `fbh1`, `rad59`, `mlh2`, `dun1` and `cry_dash` the hit count is therefore mostly the sibling family. **These 7 steps cannot be read at all without placement.**
- Two overlaps were not predicted by step 2: `rad55` with `rad57` (4,770 proteins) and with `dmc1` (3,825). The `rad55` floor is 16.1, and with real proteins from other lineages the RecA-family members reach it. `rad55` is a "search hit only" step.
- Separations that held in the search: `rad51` and `dmc1` share no protein in the top 60 pairs; neither do `atr` and `atm`, the glycosylases, the Rad2/XPG nucleases, the ligases, `ku70` and `ku80`, or `mgmt` and `atl`. This is what step 2 predicted. It is a statement about the floors, not about correct assignment.
- The `chek2` HMM hits 135,406 proteins (5.87 per genome with a hit): with a floor of 220.5 it collects protein kinases in general. The decoys SNF1, CMK1 and MEK1 scored above this floor in step 2.

## 6. The 12 "search hit only" steps (owner decision 5)

| Step | Floor | Rows | Genomes | Share | Rows below 2x floor |
|---|---|---|---|---|---|
| `rad55` | 16.1 | 29,243 | 19,040 | 81.5% | 15,347 |
| `rad1` | 18.3 | 23,473 | 22,644 | 96.9% | 273 |
| `fbh1` | 20.5 | 12,865 | 12,074 | 51.7% | 12,151 |
| `rev7` | 22.5 | 43,722 | 22,695 | 97.1% | 21,051 |
| `polx` | 25.0 | 37,443 | 19,964 | 85.4% | 2,356 |
| `tdp1` | 30.2 | 27,735 | 20,120 | 86.1% | 7,888 |
| `topbp1` | 31.3 | 21,845 | 20,853 | 89.2% | 3,260 |
| `rad59` | 31.3 | 16,267 | 15,517 | 66.4% | 13,515 |
| `tipin` | 37.0 | 22,442 | 21,743 | 93.0% | 5,738 |
| `csa` | 46.6 | 43,210 | 20,834 | 89.1% | 24,872 |
| `alka` | 47.4 | 21,829 | 20,939 | 89.6% | 1,276 |
| `rad17` | 49.8 | 22,697 | 21,932 | 93.8% | 5,369 |

These counts are search hits only. For `fbh1` (94% of rows below twice the floor), `rad59` (83%), `csa` (58%), `rad55` (52%) and `rev7` (48%) most rows sit just above the floor. For `rad1`, `alka` and `polx` few rows are near the floor (1%, 6%, 6%), so most of their hits score well above it; that does not make them step calls (`polx` hits include family X polymerases of other types, as the decoys showed in step 2).

## 7. Negative results

- No step call exists. No count in this note is a count of orthologs.
- `blm`, `xpb` and probably `rad16_ggr` have floors above most of their family. Their low shares are not usable.
- 7 steps (`rdh54`, `mlh3`, `fbh1`, `rad59`, `mlh2`, `dun1`, `cry_dash`) are dominated by proteins that are also hits of a sibling step.
- `chek2` collects kinases in general (135,406 rows).
- `rad55` overlaps `rad57` and `dmc1`, which step 2 did not predict from the references.
- 6 genomes have protein files with a prefix that is not in the genome table. The alias table explains all 6; the genome table itself is not fixed.
- The projection missed `mutyh` (ratio 1.42) and `blm` (0.29); both have few rows, so one 200-genome chunk is a poor sample for them.

## 8. Not done here

- No tree placement (step 5), no joint tree, no step calls, no gain or loss analysis, no comparison with the pigment, ROS or metal pathways.
- No tblastn absence check and no check of gene-model quality for genomes without a hit.
- No lowered or raised cutoff. The rule floors were used as signed off. A second pass for `blm`, `xpb` and `rad16_ggr` needs an owner decision (PROPOSED: search these three at the best decoy score and let placement decide; values 477.9, no decoy hit, and 157.9 from the step 2 note, not applied).
- No taxon breakdown of the hits (phylum or class per step).
- No check of the control lineages named in the candidate-set note (*Hanseniaspora*, powdery mildews).
- The tool fixes of `bin/score_refs_decoys.py` (owner decision 6) are open.
- The full test suite was not rerun after the search; no file under `bin/`, `pathway_census/` or `tests/` changed since the last run (897 passed, 3 skipped).

## 9. Files

- `analysis/pathway_census/results/search/dna_repair_full/`: `RUN.md`, `summary.txt`, `summary/` (4 tables), `submit.txt`, `hmms_all.sha256`, `searched.chunk*.tsv`, `timing.chunk*.tsv` (committed); `candidates.chunk*.PROVISIONAL.tsv.zst` and job logs (not committed, 49 MB).
- `analysis/pathway_census/results/step3/dna_repair_all/`: `RUN.md`, `projection.tsv`, `step_pathway.tsv`, `hmms_all.sha256`, `manifests.sha256`, `timing_size200/` (timing and searched tables).
- `analysis/pathway_census/results/manifests/`: `chunk_manifest.size1000.tsv.zst`, `prefix_aliases.6rows.tsv` (committed); the copies of the melanin manifests (not committed).
- Code: `slurm/search_chunk_array_wrapper.sbatch`, `curation_scripts/dna_repair/step4_summary.py`.
