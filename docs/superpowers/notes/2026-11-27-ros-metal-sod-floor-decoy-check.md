---
title: "sod_cuzn floor: decoy check and effect of a lower floor"
subtitle: "Owner decision 1 of 2026-11-27. The rule table is not changed. A floor is PROPOSED; the owner decides."
date: 2026-11-27
---

::: {.callout-important}
## Status and limits

- Labels: MEASURED = from a file or log named here; PROPOSED = a choice; UNVERIFIED = not checked. PROVISIONAL.
- **Nothing in the rule table or the step files was changed.** The `sod_cuzn` floor stays 242.7 (lowest leave-one-out score). This note only measures what a lower floor would do.
- The extra search used the unchanged `sod_cuzn` HMM at a floor of 100 on all 23,376 genomes (12 chunks of 2,000 genomes; `results/step5/ros_metal/sod_floor_check/search/`). Rows below 100 were not searched.
- The extra hits were placed on the existing SOD tree (the no-outgroup clade files; `sod_floor_check/place/`). 4,274 of 4,324 extracted domains were placed; 50 had fewer than 5 aligned sites and were not placed; 4 rows had no domain.
- The SOD tree has few non-Ascomycota representatives (section 4). A hit that places "outside the target" may be near no leaf at all.
:::

## 1. Scores on the `sod_cuzn` HMM (MEASURED)

| Group | Highest score | Source |
|---|---|---|
| Decoys of `sod_cuzn` in the curated set (Q5AD07, Q5AD05; P40202 and Q4X1K0 give no hit) | 41.8 (Q5AD07) | `inputs_sod/screen_refs_decoys.tsv` |
| Other-step references (4 Cu-only SODs, 5 CCS) | 41.8 (Cu-only SODs: 31.1 to 41.8; D4B5D4 and all CCS: no hit at E 1000) | same |
| Reviewed non-SOD relatives in Pfam PF00080 (10 entries; `inputs_sod/screen_family.tsv`) | **134.6** (Q6PWT7, a mammalian CCS); 5 animal CCS entries score 119.2 to 134.6; the others 33.5 to 44.2 | MEASURED |
| Reviewed entries named "superoxide dismutase" (185 entries, fungal and non-fungal) | 157 of 185 score below 242.7; 111.8 to 142.3 for 11 of them (for example Q12548, the named leaf, 142.3) | MEASURED |
| The five unverified ROS SOD picks | 145.2 to 212.1 (A0A0L0HHV4 145.2; A0A0L0HUG3 148.5; A0A0B7NQ85 155.8; A0A067M5C9 197.6; A0A0C9MSW7 212.1) | `sod_joint/extra_picks/hmm_choice.tsv` |

- The curated decoys never exceed 41.8, so a floor of 145 or 140 is far above them (by 98 to 103 bits). The highest non-SOD relative is a mammalian CCS at 134.6.
- A floor near 145 does admit all five picks, but the lowest pick is 145.2: the margin is 0.2 bit. A floor of 140 admits all five (margin 5.2 bits for the lowest) and stays 5.4 bits above the highest non-SOD relative (134.6).
- A floor of 140 would exclude reviewed SODs that score 111.8 to 139.9 (the 133 to 140 range holds several short fragments, UNVERIFIED which are full-length).
- UNVERIFIED: that the five picks are Cu/Zn SODs. Their UniProt name is "Superoxide dismutase [Cu-Zn]".

## 2. Extra hits and genomes by floor (MEASURED, `sod_floor_check/floor_table.tsv`)

Denominators: genomes of the phylum with proteins (Basidiomycota 3,242; Mucoromycota 292; Chytridiomycota 83; Ascomycota 19,203). "Genomes gaining a first hit" = genomes with an extra row and no row at 242.7. At 242.7: genomes with a hit Basidiomycota 464, Mucoromycota 0, Chytridiomycota 0, Ascomycota 18,464.

| Floor | Phylum | Extra rows | Genomes with extra rows | Genomes gaining a first hit |
|---|---|---|---|---|
| 150 | Basidiomycota | 1,873 | 1,383 | 1,318 |
| 150 | Mucoromycota | 756 | 288 | 288 |
| 150 | Chytridiomycota | 73 | 50 | 50 |
| 150 | Ascomycota | 505 | 492 | 199 |
| 145 | Basidiomycota | 1,932 | 1,405 | 1,339 |
| 145 | Mucoromycota | 769 | 288 | 288 |
| 145 | Chytridiomycota | 132 | 54 | 54 |
| 145 | Ascomycota | 545 | 532 | 217 |
| 140 | Basidiomycota | 1,959 | 1,420 | 1,354 |
| 140 | Mucoromycota | 772 | 288 | 288 |
| 140 | Chytridiomycota | 136 | 54 | 54 |
| 140 | Ascomycota | 566 | 551 | 229 |
| 100 | Basidiomycota | 2,047 | 1,460 | 1,393 |
| 100 | Mucoromycota | 787 | 289 | 289 |
| 100 | Chytridiomycota | 177 | 59 | 59 |
| 100 | Ascomycota | 785 | 765 | 269 |

(Floors 200 and 175 are in the file.) At 242.7, 0 of 292 Mucoromycota and 0 of 83 Chytridiomycota genomes have a hit. A floor of 140 gives a hit in 288 of 292 Mucoromycota (98.6%) and 54 of 83 Chytridiomycota (65.1%) genomes, and adds a first hit to 1,354 of 3,242 Basidiomycota genomes (41.8%).

## 3. Extra hits that place in the `sod_cuzn` target of the SOD tree (MEASURED, `sod_floor_check/floor_placement.tsv`, `floor140_placement.tsv`)

| Floor | Phylum | Extra rows | In `sod_cuzn` target | Genomes with an extra row in the target |
|---|---|---|---|---|
| 140 | Basidiomycota | 1,959 | 877 (44.8%) | 781 |
| 140 | Mucoromycota | 772 | 66 (8.5%) | 57 |
| 140 | Chytridiomycota | 136 | 3 (2.2%) | 3 |
| 140 | Ascomycota | 566 | 470 (83.0%) | 462 |
| 145 | Basidiomycota | 1,932 | 872 (45.1%) | 777 |
| 145 | Mucoromycota | 769 | 66 (8.6%) | 57 |
| 145 | Chytridiomycota | 132 | 3 (2.3%) | 3 |
| 100 | Basidiomycota | 2,047 | 910 (44.5%) | 797 |
| 100 | Mucoromycota | 787 | 66 (8.4%) | 57 |
| 100 | Chytridiomycota | 177 | 4 (2.3%) | 4 |

At 140, Mucoromycota extra rows that fall in the Cu-only target: 7 at 145 (floor 145: 7 of 769) and 8 Chytridiomycota rows at 145; the rest lie on the other side or are unassigned. The three picks that were placed on this tree before (section 7 of the SOD note) were also outside the target (4 of 5 unassigned, 1 in the Cu-only target).

## 4. Reading and PROPOSED floor

- Most Mucoromycota and Chytridiomycota extra hits do not place in the `sod_cuzn` target. The SOD tree has few representatives of these phyla (the 897 clusters include 27 Mucoromycota and 16 Chytridiomycota; the draw of 300 kept few), so the tree cannot say whether these proteins are Cu/Zn SODs. The HMM score says they are more SOD-like than any curated decoy (above 140 against at most 41.8 for decoys).
- **PROPOSED floor for `sod_cuzn`: 140.** It is above the highest non-SOD relative (134.6, a mammalian CCS) and below the lowest of the five picks (145.2). It would add hits in 288 of 292 Mucoromycota, 54 of 83 Chytridiomycota and 1,354 more Basidiomycota genomes (first hits), of which 44.8% (Basidiomycota) to 8.5% (Mucoromycota) place in the target.
- Before using it: a tree with representatives of the extra hits (the 4,324 domains) in the SOD tree, and a check that the five picks and the extra Mucoromycota hits align to the Cu/Zn fold. Not done.
- Owner decision: keep 242.7, or adopt 140 (or another value). The rule table is unchanged.
