---
title: "DNA repair genes in 23,376 BFD fungal genomes: placed calls, clade presence, gain and loss"
subtitle: "DRAFT for analysis/pathway_census/reports/dna_repair/REPORT.md. PROVISIONAL. 46 placed steps, 35 steps shown as family present only."
date: 2026-11-29
author: "Stajich Lab (curation agent, branch pathway-census-dnarepair)"
---

<!-- Draft written by a subagent. The Write tool refuses REPORT.md-type names, so this file is a note. The main session installs it as the report. Labels: MEASURED = read from a file named here. PROPOSED = a choice by the agent. UNVERIFIED = not checked. -->

::: {.callout-important}
## What this is, and where it stops being reliable

- This is a **working analysis of tree-placed HMM hits, not a gene census and not a function call.** Nothing was tested at the bench. All results are PROVISIONAL: the 8 pathway files have `verified: false`.
- A "placed call" means that at least one protein of the genome has label `assigned` for the step. The protein lies in the tree region (the "target") bounded by the references of the sibling steps on a joint tree. The region is not an ortholog set. For `rad6` the region is bounded by 4 curated decoys and holds 7 of 11 leaves; the 22,714 HMM hits form only 2 clusters at 0.5 identity.
- **Only 46 of 81 steps are placed calls.** The other 35 are shown as "family present" (HMM hit only, or no usable target). They are not used in the gain and loss analysis (section 5). Of the 46, 44 are modelled (`blm` has too few present tips; `xpg` has a degenerate fit).
- Denominator: 23,376 searched genomes. 987 genomes have no protein file. They are not in the search and are never counted as absent.
- A missing placed call can be a loss, a cutoff effect, a divergent protein or an incomplete assembly. No BUSCO filter and no tblastn absence check were applied.
- Gain and loss: 1,613 tips (genus representatives, Microsporidia dropped), 1,609 with data. Most events are on tip edges. Near-universal steps carry little information on gains (section 6).
- The module grouping into 8 pathways is accepted by the owner (2026-11-29). `xpg` is not modelled for gain and loss (degenerate Mk fit) and is not in any pair test. `nhej` and `tls` use a different null root than the other six modules (section 6.4).
:::

## 1. Findings

All numbers are MEASURED from the files named in section 8, unless marked.

- **46 steps are placed calls, 35 are family present.** Of the 35: 21 have no tree (14 with no usable decoys, 7 with an HMM hit only and no alignable decoy), 4 have a target that holds more than 90% of the tree (`rad52`, `srs2`, `lig4`, `ddb1`), 4 have an unstable target in 100 replicates (`rdh54` 60/100, `fancm` 74/100, `chek1` 76/100, `csa`), 2 have a target inside the target of a sibling (`rad59`, `fbh1`), 1 has no target (`chek2`) and 3 have no clade against the decoys (`polx`, `parp`, `alkb`).
- **Copy number is 1 in the median genome for all 46 steps** (median copies among genomes with a call; 21 of 46 steps have a mean of 1.03 or less; the mean ranges from 1.000 to 1.195). The largest copy number in one genome is `xpb` 75, then `rad6` 18 (section 4). Genomes with two or more copies are 0 to 3,084 per step.
- **Step prevalence differs a lot between steps.** Share of the 23,376 genomes with a call: `blm` 0.4% (101 genomes), `mutyh` 13.1%, `mgmt` 17.2%, `dun1` 22.9%, `mlh2` 35.0%, `xpb` 98.7%, `rad16_ggr` 97.5%.
- **Several steps are limited to clades.** `dun1` has a call in 98.5% of Pichiomycetes (2,929 genomes) and 96.3% of Saccharomycetes (2,560), and in 0.0% of 24 of the 27 classes shown (0.3% in Dipodascomycetes). `mlh2` has no call in the 9 Basidiomycota classes shown, nor in Schizosaccharomycetes (67 genomes), Kickxellomycetes (158) and Mortierellomycetes (100): 0.0% in 12 of 27 classes. `msh1` is 0.0% in 7 of the 27 classes (section 3).
- **Gain and loss** (section 6; 44 modelled steps in 8 modules; 1,609 tips with data). `xpg` is not modelled (degenerate fit) and `blm` is not modelled (too few present tips). Summed over steps: 823 gains and 3,299 losses (87% and 91% on tip edges), 5,453 uncertain branches. ARD has the lower AIC for 33 of 44 steps. 5 steps have 0 gains. Losses outnumber gains for 38 of 44 steps. **6 modelled steps (and `xpg`, which is not modelled) are present in 95% or more of the tips and carry little information on gains (section 6.3).**
- **Co-events** (section 6.4): 51 of 472 pair-by-type rows have q below 0.05 against the prevalence-matched null (49 co-losses, 2 co-gains). The BH families have 472 rows in total (496 before `xpg` was removed). On internal edges 0 of 50 hits in 7 modules have q below 0.05. Most of the pairs include a near-universal step. `nhej` and `tls` use a different null root (section 6.4).

## 2. Per-step calls, labels and reasons

Labels come from `results/step5/dna_repair_v3/step_labels.b100.PROVISIONAL.tsv` (81 steps). The rule (stability rule, wording of 2026-11-29): a step is `target` if and only if (a) the target holds at most 90% of the leaves of the tree, (b) the target clade of the best tree is present in at least 80% of the bootstrap (NNI) trees, and (c) at least 50% of the proteins of the step that lie in the target are exclusive. A protein is exclusive if it is not in the target of any other step of the comparison set. The comparison set is the set of steps placed on the same tree (definition in `curation_scripts/dna_repair_placement/dr_exclusive.py`: a protein is exclusive for step S if its call is `target` under the clade file of S and not `target` under the clade file of any other step of the tree). The share is `in_target_only_of_this_step` over `in_target` in `step_exclusive.PROVISIONAL.tsv`. Term (c) is label D when the share is below 0.5. Replicates are 50 NNI trees; 100 for the trees with a label-changing step (`snf2`, `sf2hel`, `chek`, `mgmt_atl`). `dun1` is `target` with the flag "unstable leaf set" (median Jaccard below 0.5); the flag was cleared for `msh2` and `xpd` after the rebuild.

| module | step | tree | target / tree leaves | NNI trees with target | flag | genomes (% of 23,376) | assigned proteins | median_copies | max copies | genomes with 2+ copies |
|---|---|---|---|---|---|---|---|---|---|---|
| dna_repair_mmr | mlh1 | mutl | 107 / 407 | 50/50 |  | 21,959 (93.9%) | 22571 | 1 | 5 | 574 |
| dna_repair_mmr | mlh2 | mutl | 107 / 407 | 50/50 |  | 8,190 (35.0%) | 8403 | 1 | 5 | 192 |
| dna_repair_mmr | mlh3 | mutl | 92 / 407 | 50/50 |  | 12,026 (51.5%) | 12370 | 1 | 6 | 320 |
| dna_repair_mmr | pms2 | mutl | 101 / 407 | 47/50 |  | 22,546 (96.5%) | 23760 | 1 | 12 | 1105 |
| dna_repair_mmr | msh1 | muts | 114 / 412 | 50/50 |  | 18,594 (79.5%) | 19023 | 1 | 5 | 405 |
| dna_repair_mmr | msh2 | muts | 95 / 412 | 50/50 |  | 22,594 (96.7%) | 23313 | 1 | 10 | 680 |
| dna_repair_mmr | msh3 | muts | 165 / 412 | 50/50 |  | 22,053 (94.3%) | 22562 | 1 | 5 | 483 |
| dna_repair_mmr | msh6 | muts | 38 / 412 | 50/50 |  | 21,092 (90.2%) | 21596 | 1 | 5 | 475 |
| dna_repair_hr | dmc1 | reca | 7 / 411 | 48/50 |  | 9,613 (41.1%) | 10016 | 1 | 4 | 382 |
| dna_repair_hr | rad51 | reca | 6 / 411 | 50/50 |  | 16,380 (70.1%) | 16811 | 1 | 4 | 404 |
| dna_repair_hr | rad55 | reca | 167 / 411 | 47/50 |  | 17,370 (74.3%) | 18404 | 1 | 9 | 929 |
| dna_repair_hr | rad57 | reca | 225 / 411 | 40/50 |  | 16,189 (69.2%) | 16624 | 1 | 4 | 414 |
| dna_repair_ner | csb | snf2 | 32 / 458 | 100/100 |  | 16,625 (71.1%) | 17026 | 1 | 4 | 382 |
| dna_repair_ner | rad16_ggr | snf2 | 140 / 458 | 97/100 |  | 22,779 (97.5%) | 23651 | 1 | 4 | 804 |
| dna_repair_tls | rad5 | snf2 | 149 / 458 | 96/100 |  | 20,711 (88.6%) | 21237 | 1 | 4 | 500 |
| dna_repair_hr | rad54 | snf2 | 15 / 458 | 100/100 |  | 21,919 (93.8%) | 22420 | 1 | 5 | 476 |
| dna_repair_hr | blm | sf2hel | 14 / 413 | 100/100 |  | 101 (0.4%) | 101 | 1 | 1 | 0 |
| dna_repair_ner | xpb | sf2hel | 206 / 413 | 100/100 |  | 23,061 (98.7%) | 26653 | 1 | 75 | 3084 |
| dna_repair_ner | xpd | sf2hel | 4 / 413 | 100/100 |  | 19,251 (82.3%) | 19646 | 1 | 4 | 374 |
| dna_repair_uv_direct | cpd_photolyase | photolyase | 114 / 310 | 48/50 |  | 16,613 (71.1%) | 19846 | 1 | 6 | 2896 |
| dna_repair_uv_direct | cry_dash | photolyase | 144 / 310 | 47/50 |  | 10,998 (47.0%) | 11791 | 1 | 6 | 711 |
| dna_repair_uv_direct | photolyase_64 | photolyase | 52 / 310 | 50/50 |  | 10,323 (44.2%) | 10604 | 1 | 4 | 270 |
| dna_repair_mmr | exo1 | xpg_nuc | 150 / 309 | 49/50 |  | 22,124 (94.6%) | 24354 | 1 | 9 | 2011 |
| dna_repair_ber | fen1 | xpg_nuc | 9 / 309 | 50/50 |  | 21,534 (92.1%) | 22148 | 1 | 4 | 586 |
| dna_repair_ner | xpg | xpg_nuc | 150 / 309 | 45/50 |  | 22,573 (96.6%) | 23401 | 1 | 6 | 767 |
| dna_repair_ner | ercc1 | ercc4 | 103 / 310 | 48/50 |  | 21,038 (90.0%) | 21698 | 1 | 11 | 602 |
| dna_repair_hr | mus81 | ercc4 | 104 / 310 | 44/50 |  | 13,725 (58.7%) | 14008 | 1 | 4 | 267 |
| dna_repair_ner | xpf | ercc4 | 103 / 310 | 45/50 |  | 21,595 (92.4%) | 22315 | 1 | 6 | 662 |
| dna_repair_ber | alka | hhgpd | 107 / 409 | 50/50 |  | 20,869 (89.3%) | 21758 | 1 | 7 | 799 |
| dna_repair_ber | mutyh | hhgpd | 88 / 409 | 50/50 |  | 3,059 (13.1%) | 3162 | 1 | 3 | 102 |
| dna_repair_ber | nthl1 | hhgpd | 108 / 409 | 48/50 |  | 21,503 (92.0%) | 23913 | 1 | 9 | 2149 |
| dna_repair_ber | ogg1 | hhgpd | 106 / 409 | 46/50 |  | 19,762 (84.5%) | 20302 | 1 | 4 | 506 |
| dna_repair_ber | tdg | udg | 242 / 269 | 50/50 |  | 14,802 (63.3%) | 15618 | 1 | 10 | 742 |
| dna_repair_ber | ung | udg | 38 / 269 | 50/50 |  | 20,791 (88.9%) | 21631 | 1 | 4 | 789 |
| dna_repair_ber | lig1 | ligase | 11 / 307 | 50/50 |  | 21,622 (92.5%) | 22177 | 1 | 5 | 523 |
| dna_repair_nhej | ku70 | ku | 158 / 309 | 50/50 |  | 22,100 (94.5%) | 22776 | 1 | 5 | 623 |
| dna_repair_nhej | ku80 | ku | 155 / 309 | 50/50 |  | 21,751 (93.0%) | 22597 | 1 | 8 | 762 |
| dna_repair_tls | polh | yfam | 111 / 306 | 50/50 |  | 22,173 (94.8%) | 23778 | 1 | 5 | 1539 |
| dna_repair_tls | polk | yfam | 84 / 306 | 43/50 |  | 16,228 (69.4%) | 16767 | 1 | 4 | 513 |
| dna_repair_tls | rev1 | yfam | 111 / 306 | 47/50 |  | 21,969 (94.0%) | 22602 | 1 | 5 | 595 |
| dna_damage_sensing_checkpoint | dun1 | chek | 28 / 307 | 100/100 | unstable leaf set | 5,353 (22.9%) | 5574 | 1 | 5 | 203 |
| dna_damage_sensing_checkpoint | atm | pikk | 192 / 309 | 50/50 |  | 21,493 (91.9%) | 22243 | 1 | 5 | 700 |
| dna_damage_sensing_checkpoint | atr | pikk | 156 / 309 | 50/50 |  | 21,178 (90.6%) | 21771 | 1 | 5 | 558 |
| dna_repair_uv_direct | atl | mgmt_atl | 81 / 208 | 100/100 |  | 13,822 (59.1%) | 14170 | 1 | 4 | 327 |
| dna_repair_uv_direct | mgmt | mgmt_atl | 149 / 208 | 100/100 |  | 4,032 (17.2%) | 4187 | 1 | 4 | 144 |
| dna_repair_tls | rad6 | rad6 | 7 / 11 (rad6 tree) | 50/50 |  | 21,876 (93.6%) | 22714 | 1 | 18 | 766 |

*"Target / tree leaves" is the leaves of the target region over the leaves of the tree. "NNI trees with target" is the number of replicate trees where the rule gives a target; it is not the probability that the label is correct. Assigned proteins are rows with label `assigned`. Median copies is over genomes with a call. `rad6` comes from `results/step5/dna_repair/rad6` (tree with curated decoys), not from `dna_repair_v3`. For 45 steps the genome count equals `genomes_with_target_protein` in `b100_step_calls.PROVISIONAL.tsv` (0 differences); `rad6` equals 21,876 genomes in `2026-11-27-dna-repair-27-steps-decoys.md`.*

**Reading trap: a call is a region, not a gene.** `rad6` has 22,714 of 22,714 HMM hits in its target and 21,876 genomes (93.6%). The step is almost the HMM hit. It says that the hits are closer to the Rad6 references than to the 4 other UBC E2 decoys. It does not separate subfamilies.

**Reading trap: `rad6` is a placed call with a weaker basis (owner decision 2026-11-29: counted as placed).** Numbers: 21,876 genomes (93.6% of 23,376), 22,714 proteins, 2 clusters at 0.5 identity (so 2 representative leaves in the tree), 4 decoys (P15731, P52490, P14682, P21734; other UBC E2 enzymes), target 7 of 11 leaves. The tree comes from the first extraction run (`results/step5/dna_repair/rad6`, domains read from `seqdb`). It was not part of the 18 trees that were re-extracted and rebuilt, and the extraction fix was not applied to it. The `seqdb` and search protein files differ for 135 genomes (`2026-11-27-dna-repair-extraction-fix-before-after.md`); the effect on `rad6` was not tested (UNVERIFIED). Term (b) of the stability rule: the label row says 50 of 50 NNI trees from the first run; the 100-replicate set (`b100`) was not run for `rad6` and the label does not come from it. Term (b) at 100 replicates is not available. UNVERIFIED whether the first-run 50 NNI trees are an adequate substitute.

**Reading trap: two genome counts per step.** The search table (`search_hits_per_step`) counts genomes with an HMM hit. The call table counts genomes with a placed protein. For `dun1` the share falls from 96.2% (HMM) to 22.9% (placed). For `mlh3` it falls from 97.6% to 51.5%.

## 3. Clade presence

Table: `results/gainloss/dna_repair/calls_all_genomes/presence_by_class_wide.tsv` (percent of genomes with a placed call; 27 classes with at least 25 genomes; rows in taxonomy order: phylum order Ascomycota, Basidiomycota, Mucoromycota, Zoopagomycota, Chytridiomycota, Blastocladiomycota, other phyla; then subphylum and class alphabetical). Long form with counts: `presence_by_class.tsv`.

- **Classes hidden by the cut.** 42 classes with fewer than 25 genomes are hidden (`class_cut_report.tsv`). The 177 genomes with no class label are hidden and counted. Shown: 27 classes, 22,976 genomes; plus 177 with no label; plus 223 genomes in the 42 hidden classes = 23,376 (MEASURED sum).
- **Reading trap: percent of genomes is not percent of lineages.** Eurotiomycetes (3,201), Sordariomycetes (5,981) and the yeast classes are large because many strains were sequenced.
- Descriptive examples (MEASURED; no cause is claimed): `rad51` has a call in 97 to 98% of Dothideomycetes, Eurotiomycetes and Sordariomycetes, 4.8% of Dipodascomycetes, 2.8% of Pichiomycetes and 0.0% of Mucoromycetes and Pucciniomycetes. `cpd_photolyase` is 98.8% in Dothideomycetes and 0.0% in Schizosaccharomycetes. `fen1` is 0.6% in Kickxellomycetes (158) and 0.0% in Neocallimastigomycetes (25). `ku70` and `ku80` are 0.0% in Kickxellomycetes. The cause of these gaps (loss, divergence, cutoff) was not tested (UNVERIFIED).
- A figure is not made here (not done, section 7).

## 4. Copy number

Table: `step_calls_summary.tsv` (columns `median_copies_among_genomes_with_call`, `mean_copies_among_genomes_with_call`, `max_copies`, `genomes_with_2plus_copies`). Copies = number of `assigned` proteins of the genome in the step.

- The median is 1 for all 46 steps. The mean is between 1.000 (`blm`) and 1.195.
- Highest means: `cpd_photolyase` 1.195 (2,896 of 16,613 genomes with a call have 2 or more copies), `xpb` 1.156 (3,084 of 23,061), `nthl1` 1.112, `exo1` 1.101.
- Highest single genome: `xpb` 75 copies, `rad6` 18, `pms2` 12, `ercc1` 11, `msh2` 10. These can be placement or assembly effects (UNVERIFIED; no genome was checked).
- **Reading trap: copies are proteins, not loci.** Isoforms and fragments of one gene count as copies. Gene models were not checked.

## 5. Negative results: the 35 family-present steps

These steps are shown as family present and are **not** used in the gain and loss analysis. Table: `family_present_steps.tsv` (step, module, tree, reason, genomes with an HMM hit).

| Group | n | Steps | Why not a placed call |
|---|---|---|---|
| No tree, no usable decoys | 14 | apex2, endo4, tdp1, uvde, rad18, rad1, rad17, rpa1, topbp1, xpc, rad23, rad7_ggr, mre11, rad50 | No decoy with at least 10 bits and at least 0.5 HMM coverage (minimum 2). A one-step tree has no boundary. |
| No tree, HMM hit only | 7 | mpg, rev7, rev3, rfx, timeless, tipin, xpa | No curated decoy, or fewer than 2 alignable; a search for UniProt decoys gave fewer than 2 alignable non-step decoys. |
| Target holds more than 90% of the tree leaves | 4 | rad52, srs2, lig4, ddb1 | The target is the rest of the tree after the sibling. |
| Target unstable | 4 | rdh54 (60/100 replicates), fancm (74/100), chek1 (76/100), csa | Below the 80% rule. UNVERIFIED whether 1,000 replicates would move `fancm` or `chek1` across 0.80. |
| Target inside the target of a sibling | 2 | rad59, fbh1 | Exclusive target proteins (`dna_repair_v3/step_exclusive.PROVISIONAL.tsv`): `rad59` 0 of 6,940, `fbh1` 62 of 1,815. Below half, so label D. One reference each. |
| No target in the best tree | 1 | chek2 | The references of `chek2` are not isolated from `dun1`. |
| No clade against decoys | 3 | polx, parp, alkb | The references are not isolated from the new decoys. The two viral decoys of `alkb` are of doubtful value (UNVERIFIED). |

*HMM-hit genomes of these steps range from 18 (`mpg`, 0.1%) to 23,065 (`chek2`, 98.7%). An HMM hit count is not a call and is not shown as one.*

Other negative or limiting results:

- `blm` is a placed call in 101 genomes (0.4%). It stays "search hit only" by owner decision. Among the genus tips it has 2 present tips, so it is **not modelled** for gain and loss (section 6.1).
- `xpg`: the Mk fit is degenerate. It is shown in the presence tables only and is not modelled (section 6.5).
- Near-universal steps have little power for gains (section 6.3).

## 6. Gain and loss on the genus tree

### 6.1 What was modelled

- **Steps.** Only the 46 steps labelled `target` are placed calls. The 35 family-present steps are not modelled. `blm` is dropped because it has 2 present and 1,618 absent tips (rule, PROPOSED: at least 5 present and 5 absent tips; same minimum as the melanin run for present tips). `xpg` is also not modelled (owner decision 2026-11-29; degenerate Mk fit, section 6.5). It stays in the presence tables and the class heatmap tables. **44 steps are modelled.**
- **Tips.** One genome per genus: `genus_representatives.tsv` of the BFD dashboard (1,654 genomes, 1,654 genera). The same file was used for the carotenoid, melanin and mycosporine runs. The rule that chose the genome of each genus is not documented where I looked (UNVERIFIED). The 30 Microsporidia tips are dropped (as in the earlier runs), which leaves 1,613 tips of the FastTree support tree. 1,609 tips have data. 4 representatives have no searched genome and are NA. 11 of the 1,654 representatives are not in the tree.
- **Root and models.** Rooted on the 6 Blastocladiomycota tips; Chytridiomycota (36 tips) as second root. Mk models by castor, ER and ARD, per step; the model with the lower AIC is used. A branch is a gain or loss only when both ends have probability 0.8 or more. Otherwise it is "uncertain".
- **Modules (accepted by the owner, 2026-11-29, as stated).** Each of the 46 target steps goes to the pathway file that lists it. Each of the 81 steps is in exactly one of the 8 files. The files are drafts (`verified: false`). Co-events are tested only inside a module. The module is not a claim that the steps work together.

| Module (pathway file) | Modelled steps |
|---|---|
| `dna_repair_mmr` (9) | mlh1, mlh2, mlh3, pms2, msh1, msh2, msh3, msh6, exo1 |
| `dna_repair_ber` (8) | fen1, alka, mutyh, nthl1, ogg1, tdg, ung, lig1 |
| `dna_repair_ner` (7 target steps, 6 modelled) | csb, rad16_ggr, xpb, xpd, ercc1, xpf (`xpg` not modelled: degenerate fit) |
| `dna_repair_hr` (6 of 7) | dmc1, rad51, rad55, rad57, rad54, mus81 (`blm` not modelled) |
| `dna_repair_tls` (5) | rad5, polh, polk, rev1, rad6 |
| `dna_repair_uv_direct` (5) | cpd_photolyase, cry_dash, photolyase_64, atl, mgmt |
| `dna_damage_sensing_checkpoint` (3) | dun1, atm, atr |
| `dna_repair_nhej` (2) | ku70, ku80 |

*A step can sit in a module that does not match its best-known role (for example `rad5` is in `tls`, `exo1` in `mmr`, `mus81` in `hr`, `fen1` in `ber`). The pathway file decides, not the agent's reading of biology. The grouping into 8 pathways (mmr, ber, ner, hr, tls, uv_direct, sensing, nhej) is accepted as stated.*

### 6.2 Gains and losses per step

| module | step | tips present / absent | prevalence | near-universal (>=95%) | model | dAIC ARD-ER | gains (tip/int) | losses (tip/int) | uncertain | gains/losses under ER |
|---|---|---|---|---|---|---|---|---|---|---|
| dna_damage_sensing_checkpoint | dun1 | 107 / 1,502 | 6.7% |  | ER | 0.0 | 1 (0/1) | 1 (1/0) | 0 | 1/1 |
| dna_damage_sensing_checkpoint | atm | 1,420 / 189 | 88.2% |  | ARD | -3.6 | 16 (13/3) | 66 (64/2) | 55 | 5/74 |
| dna_damage_sensing_checkpoint | atr | 1,388 / 221 | 86.3% |  | ER | 0.3 | 8 (4/4) | 89 (81/8) | 82 | 8/89 |
| dna_repair_ber | fen1 | 1,437 / 172 | 89.3% |  | ARD | -10.5 | 16 (14/2) | 56 (51/5) | 118 | 11/72 |
| dna_repair_ber | alka | 1,430 / 179 | 88.9% |  | ARD | -3.7 | 1 (1/0) | 81 (68/13) | 6 | 1/80 |
| dna_repair_ber | mutyh | 442 / 1,167 | 27.5% |  | ARD | -172.9 | 10 (8/2) | 127 (112/15) | 102 | 19/89 |
| dna_repair_ber | nthl1 | 1,452 / 157 | 90.2% |  | ARD | -42.6 | 20 (19/1) | 55 (54/1) | 280 | 4/98 |
| dna_repair_ber | ogg1 | 1,303 / 306 | 81.0% |  | ARD | -6.6 | 14 (13/1) | 123 (114/9) | 210 | 2/142 |
| dna_repair_ber | tdg | 1,156 / 453 | 71.9% |  | ARD | -7.4 | 75 (67/8) | 64 (61/3) | 197 | 33/96 |
| dna_repair_ber | ung | 1,293 / 316 | 80.4% |  | ARD | -2.7 | 3 (3/0) | 150 (138/12) | 76 | 8/133 |
| dna_repair_ber | lig1 | 1,460 / 149 | 90.7% |  | ER | 2.0 | 5 (5/0) | 84 (80/4) | 29 | 5/84 |
| dna_repair_hr | dmc1 | 635 / 974 | 39.5% |  | ARD | -59.7 | 27 (22/6) | 146 (134/12) | 321 | 69/57 |
| dna_repair_hr | rad51 | 1,032 / 577 | 64.1% |  | ARD | -21.4 | 10 (10/0) | 75 (60/15) | 42 | 12/62 |
| dna_repair_hr | rad55 | 1,208 / 401 | 75.1% |  | ER | 2.0 | 12 (12/0) | 161 (151/10) | 233 | 12/161 |
| dna_repair_hr | rad57 | 970 / 639 | 60.3% |  | ARD | -19.7 | 10 (10/0) | 90 (77/13) | 63 | 23/68 |
| dna_repair_hr | rad54 | 1,458 / 151 | 90.6% |  | ARD | -38.9 | 24 (21/3) | 59 (59/0) | 116 | 8/79 |
| dna_repair_hr | mus81 | 716 / 893 | 44.5% |  | ARD | -75.3 | 3 (3/0) | 109 (94/15) | 90 | 24/70 |
| dna_repair_mmr | mlh1 | 1,480 / 129 | 92.0% |  | ARD | -5.8 | 9 (8/1) | 65 (61/4) | 125 | 1/88 |
| dna_repair_mmr | mlh2 | 354 / 1,255 | 22.0% |  | ARD | -113.0 | 31 (24/7) | 85 (76/9) | 307 | 73/33 |
| dna_repair_mmr | mlh3 | 716 / 893 | 44.5% |  | ARD | -6.9 | 65 (54/11) | 106 (95/11) | 227 | 70/89 |
| dna_repair_mmr | pms2 | 1,554 / 55 | 96.6% | yes | ER | 1.6 | 1 (1/0) | 46 (44/2) | 5 | 1/46 |
| dna_repair_mmr | msh1 | 1,141 / 468 | 70.9% |  | ARD | -7.0 | 20 (18/2) | 124 (111/13) | 137 | 26/104 |
| dna_repair_mmr | msh2 | 1,558 / 51 | 96.8% | yes | ER | 1.9 | 0 (0/0) | 46 (44/2) | 3 | 0/46 |
| dna_repair_mmr | msh3 | 1,481 / 128 | 92.0% |  | ER | 1.9 | 5 (4/1) | 66 (60/6) | 22 | 5/66 |
| dna_repair_mmr | msh6 | 1,368 / 241 | 85.0% |  | ARD | -61.9 | 49 (42/7) | 40 (39/1) | 253 | 18/79 |
| dna_repair_mmr | exo1 | 1,501 / 108 | 93.3% |  | ARD | -26.0 | 13 (12/1) | 52 (49/3) | 150 | 1/75 |
| dna_repair_ner | csb | 949 / 660 | 59.0% |  | ARD | -34.5 | 3 (3/0) | 82 (69/13) | 59 | 15/60 |
| dna_repair_ner | rad16_ggr | 1,541 / 68 | 95.8% | yes | ER | 0.4 | 0 (0/0) | 46 (41/5) | 0 | 0/46 |
| dna_repair_ner | xpb | 1,598 / 11 | 99.3% | yes | ER | 1.9 | 0 (0/0) | 11 (11/0) | 0 | 0/11 |
| dna_repair_ner | xpd | 1,116 / 493 | 69.4% |  | ARD | -11.0 | 53 (48/5) | 93 (88/5) | 468 | 46/119 |
| dna_repair_ner | xpg | 1,552 / 57 | 96.5% | yes | not modelled: degenerate fit | n/a | n/a | n/a | n/a | n/a |
| dna_repair_ner | ercc1 | 1,489 / 120 | 92.5% |  | ARD | -53.9 | 34 (31/3) | 21 (21/0) | 389 | 1/90 |
| dna_repair_ner | xpf | 1,466 / 143 | 91.1% |  | ER | 1.5 | 2 (1/1) | 82 (74/8) | 41 | 2/82 |
| dna_repair_nhej | ku70 | 1,532 / 77 | 95.2% | yes | ARD | -0.7 | 0 (0/0) | 49 (41/8) | 3 | 0/47 |
| dna_repair_nhej | ku80 | 1,518 / 91 | 94.3% |  | ER | 1.1 | 1 (1/0) | 57 (50/7) | 13 | 1/57 |
| dna_repair_tls | rad5 | 1,336 / 273 | 83.0% |  | ARD | -26.8 | 77 (63/14) | 40 (38/2) | 110 | 16/92 |
| dna_repair_tls | polh | 1,529 / 80 | 95.0% | yes | ARD | -3.3 | 13 (10/3) | 34 (32/2) | 97 | 0/59 |
| dna_repair_tls | polk | 1,357 / 252 | 84.3% |  | ARD | -23.6 | 0 (0/0) | 68 (55/13) | 6 | 0/63 |
| dna_repair_tls | rev1 | 1,445 / 164 | 89.8% |  | ARD | -22.3 | 27 (25/2) | 54 (50/4) | 95 | 2/77 |
| dna_repair_tls | rad6 | 1,441 / 168 | 89.6% |  | ARD | -50.7 | 20 (20/0) | 52 (48/4) | 241 | 10/92 |
| dna_repair_uv_direct | cpd_photolyase | 975 / 634 | 60.6% |  | ARD | -4.9 | 80 (74/6) | 46 (40/6) | 141 | 73/50 |
| dna_repair_uv_direct | cry_dash | 896 / 713 | 55.7% |  | ARD | -6.4 | 30 (18/12) | 53 (46/7) | 73 | 34/50 |
| dna_repair_uv_direct | photolyase_64 | 771 / 838 | 47.9% |  | ARD | -48.6 | 13 (12/1) | 85 (70/15) | 83 | 28/66 |
| dna_repair_uv_direct | atl | 871 / 738 | 54.1% |  | ARD | -40.9 | 10 (9/1) | 238 (222/16) | 334 | 21/138 |
| dna_repair_uv_direct | mgmt | 80 / 1,529 | 5.0% |  | ARD | -56.2 | 12 (10/2) | 22 (20/2) | 51 | 21/6 |

*`xpg` is shown with presence only: not modelled, degenerate fit. Tips present / absent among 1,609 tips with data. `dmc1`: the gain count 27 is from the count table; the edge split 22/6 sums to 28 (section 6.5). Model = lower AIC (ARD or ER). dAIC = AIC(ARD) minus AIC(ER). Gains and losses are branches with both ends at probability 0.8 or more, under the better model; tip/int = on tip edges / on internal edges. Uncertain = branches that fail the 0.8 rule (of 3,216 per step). The last column gives gains/losses under ER for a comparison. Source: `summary_steps.tsv` in each module folder under `results/gainloss/dna_repair/`.*

What the table says (MEASURED; descriptive):

- **Models.** ARD has the lower AIC for 33 of 44 steps and ER for 11. For 32 steps the AIC difference is 2 or more in favour of ARD, for 2 steps it is 2 or more in favour of ER, and for 10 steps the two models are not distinguished (absolute difference below 2). A gain count is only meaningful with its model. The fit is not exactly repeatable: `xpb` had dAIC 2.0 in the first run and 1.9 in the rerun of the `ner` module (same data).
- **Totals over 44 steps (sum of per-step counts; steps are not independent):** 823 gains (713 on tip edges, 111 on internal edges; the tip and internal counts sum to 824 because the edge-table fit of `dmc1` differs by one, section 6.5) and 3,299 losses (2,994 tip, 305 internal), and 5,453 uncertain branches (3.9% of 141,504 step-branches). Losses outnumber gains for 38 of 44 steps. Removing `xpg` removed 0 gains, 56 losses and 7 uncertain branches (3,355 to 3,299; 5,460 to 5,453). The sums count the same lineage event once per step.
- **Gains are few, losses are many.** Five steps have 0 gains: `msh2`, `rad16_ggr`, `xpb`, `ku70`, `polk`. The largest gain counts are `tdg` 75, `cpd_photolyase` 80, `rad5` 77 and `mlh3` 65 (all ARD). The largest loss counts are `atl` 238, `rad55` 161, `ung` 150 and `dmc1` 146.
- **Most events are on tip edges:** 713 of 823 gains (87%) and 2,994 of 3,299 losses (91%). One genus representative stands for its genus. A missed gene or an incomplete assembly looks like a loss on a tip edge. Internal-edge events cannot come from one incomplete assembly.
- **Rooting.** The Chytridiomycota root gives 826 gains and 3,298 losses in total (44 steps). Gains differ in 13 steps (at most 3) and losses in 8 steps (at most 8, `mus81`); 25 of 44 steps differ in gains, losses or uncertain branches. Unlike the carotenoid run (identical counts under both roots), the counts are not identical here.
- **Parsimony and threshold sensitivity** are in `gainloss_counts.tsv` and `threshold_sensitivity.tsv` in each module folder. They are not summarised here (not done).

### 6.3 Near-universal steps carry little information

Seven steps are present in 95% or more of the 1,609 tips: `xpb` 99.3%, `msh2` 96.8%, `pms2` 96.6%, `xpg` 96.5%, `rad16_ggr` 95.8%, `ku70` 95.2%, `polh` 95.0% (marked "yes" in the table). Owner decision 2026-11-29: they stay in the main tables, with this note. `xpg` is not modelled, so 6 of the 7 have gain and loss rows. Each has 11 to 80 absent tips. Under the better model 4 of the 6 have 0 gains (`xpb`, `msh2`, `rad16_ggr`, `ku70`); `pms2` has 1 and `polh` has 13 (ARD; 0 under ER). **Their loss counts (`xpb` 11, `msh2` 46, `pms2` 46, `rad16_ggr` 46, `ku70` 49) are counts of absent tips and small absent clades, not evidence about when a lineage lost the step.** The 95% cut is a choice of the agent (PROPOSED). Nine more steps are at 90 to 95% (not marked). An absent call is not a loss: a missing placed protein can be a loss, a cutoff effect, a divergent protein or an incomplete assembly.

### 6.4 Co-events inside modules

For each pair of steps in a module and each event type (gain/gain, loss/loss, gain/loss, loss/gain), co-events are the branches where both steps have the event. The null is the prevalence-matched simulation (2,000 replicates; each replicate is drawn until its present-tip count is within 10% of the observed count; each step simulated and refitted under its own AIC-best model). The q value is BH over the pair-by-type rows of one module (4 to 144 rows), on all edges. **`xpg` is in no pair test** (owner decision 2026-11-29). The `ner` module was rerun without `xpg` (same method: N = 2,000, window 10%, prevalence-matched null, stationary root; the stationary null was rerun too): the BH family of `ner` changed from 21 pairs x 4 types = 84 tests to 15 x 4 = 60 tests. The families of the other 7 modules did not change (12, 112, 60, 144, 4, 40, 40 tests); the totals are 496 tests before and 472 after. **The matched null matches prevalence, not clade structure.** The observed present count lies inside the null 95% interval for 40 of 44 steps (`rad55`, `pms2`, `msh2` and `xpf`; `xpf` has 1,466 against an upper bound of 1,465 in the rerun). Observed losses are above the null upper bound for 4 steps (`mutyh`, `ogg1`, `rad55`, `atl`) and below the lower bound for 1 (`ercc1`); observed gains are above the upper bound for 0 steps and below the lower bound for 1 (`atl`).

**Two modules use a different root for the matched null (owner decision 2026-11-29).** `nhej` and `tls` use the ancestral-reconstruction root null (`asr_match0.1`: the root state is drawn from the reconstructed root probability). The other 6 modules use the stationary root (`stationary_match0.1`). Reason (MEASURED in `sim_params.tsv`): the best model of `ku70` and `polk` is ARD with a gain rate of 3.4e-09 and 0, so a stationary root has no present tips and the matched draw stopped ("no simulated vector within the prevalence window after 2e+06 draws"). The root probability of the reconstruction is 1.0 for both steps. The q values of `nhej` and `tls` are therefore not on the same footing as those of the other modules.

| module | matched variant | pair-by-type rows (BH family) | rows with a null | rows q<0.05 (all edges) |
|---|---|---|---|---|
| dna_damage_sensing_checkpoint | stationary_match0.1 | 12 | 12 | 1 |
| dna_repair_ber | stationary_match0.1 | 112 | 112 | 18 |
| dna_repair_hr | stationary_match0.1 | 60 | 60 | 0 |
| dna_repair_mmr | stationary_match0.1 | 144 | 144 | 19 |
| dna_repair_ner | stationary_match0.1 | 60 (84 with xpg) | 60 | 7 (11 with xpg) |
| dna_repair_nhej | asr_match0.1 | 4 | 4 | 1 |
| dna_repair_tls | asr_match0.1 | 40 | 40 | 5 |
| dna_repair_uv_direct | stationary_match0.1 | 40 | 40 | 0 |

Pairs with q below 0.05 on all edges:

| module | step_a | step_b | type | obs all | null mean all | p all | q all | obs internal | null mean internal | q internal |
|---|---|---|---|---|---|---|---|---|---|---|
| dna_damage_sensing_checkpoint | atm | atr | loss_loss | 24 | 4.407 | 0.0005 | 0.005997 | 1 | 0.449 | 1 |
| dna_repair_ber | fen1 | alka | loss_loss | 11 | 3.554 | 0.0015 | 0.01119 | 0 | 0.363 | 1 |
| dna_repair_ber | fen1 | ung | loss_loss | 15 | 5.985 | 0.0045 | 0.02963 | 0 | 0.586 | 1 |
| dna_repair_ber | fen1 | lig1 | loss_loss | 13 | 3.747 | 0.0005 | 0.005597 | 1 | 0.364 | 1 |
| dna_repair_ber | alka | mutyh | loss_loss | 20 | 3.971 | 0.0005 | 0.005597 | 3 | 0.481 | 1 |
| dna_repair_ber | alka | nthl1 | loss_loss | 14 | 2.742 | 0.0005 | 0.005597 | 0 | 0.162 | 1 |
| dna_repair_ber | alka | ung | loss_loss | 18 | 7.072 | 0.0010 | 0.007996 | 0 | 0.7885 | 1 |
| dna_repair_ber | alka | lig1 | loss_loss | 14 | 4.326 | 0.0010 | 0.007996 | 0 | 0.4965 | 1 |
| dna_repair_ber | mutyh | nthl1 | loss_loss | 11 | 3.047 | 0.0020 | 0.01399 | 0 | 0.2335 | 1 |
| dna_repair_ber | mutyh | ung | loss_loss | 29 | 7.036 | 0.0005 | 0.005597 | 0 | 0.829 | 1 |
| dna_repair_ber | mutyh | lig1 | loss_loss | 13 | 4.101 | 0.0060 | 0.03731 | 0 | 0.474 | 1 |
| dna_repair_ber | nthl1 | ogg1 | loss_loss | 16 | 3.792 | 0.0005 | 0.005597 | 0 | 0.2225 | 1 |
| dna_repair_ber | nthl1 | tdg | loss_loss | 12 | 3.095 | 0.0005 | 0.005597 | 0 | 0.194 | 1 |
| dna_repair_ber | nthl1 | ung | loss_loss | 21 | 4.716 | 0.0005 | 0.005597 | 0 | 0.2995 | 1 |
| dna_repair_ber | nthl1 | lig1 | loss_loss | 14 | 2.911 | 0.0005 | 0.005597 | 0 | 0.167 | 1 |
| dna_repair_ber | ogg1 | ung | loss_loss | 23 | 8.098 | 0.0005 | 0.005597 | 0 | 0.6685 | 1 |
| dna_repair_ber | ogg1 | lig1 | loss_loss | 18 | 4.823 | 0.0010 | 0.007996 | 0 | 0.371 | 1 |
| dna_repair_ber | tdg | ung | loss_loss | 19 | 7.005 | 0.0010 | 0.007996 | 0 | 0.6225 | 1 |
| dna_repair_ber | ung | lig1 | loss_loss | 22 | 7.16 | 0.0005 | 0.005597 | 0 | 0.7445 | 1 |
| dna_repair_mmr | mlh1 | mlh3 | loss_loss | 17 | 3.315 | 0.0005 | 0.005536 | 0 | 0.241 | 1 |
| dna_repair_mmr | mlh1 | pms2 | loss_loss | 11 | 1.75 | 0.0005 | 0.005536 | 0 | 0.139 | 1 |
| dna_repair_mmr | mlh1 | msh1 | loss_loss | 15 | 5.429 | 0.0020 | 0.01693 | 0 | 0.421 | 1 |
| dna_repair_mmr | mlh1 | msh2 | loss_loss | 10 | 1.71 | 0.0005 | 0.005536 | 0 | 0.126 | 1 |
| dna_repair_mmr | mlh1 | msh3 | loss_loss | 13 | 2.664 | 0.0005 | 0.005536 | 0 | 0.2245 | 1 |
| dna_repair_mmr | mlh1 | exo1 | loss_loss | 11 | 2.066 | 0.0005 | 0.005536 | 0 | 0.1255 | 1 |
| dna_repair_mmr | mlh3 | pms2 | loss_loss | 14 | 2.168 | 0.0005 | 0.005536 | 0 | 0.202 | 1 |
| dna_repair_mmr | mlh3 | msh2 | loss_loss | 12 | 2.056 | 0.0005 | 0.005536 | 0 | 0.193 | 1 |
| dna_repair_mmr | mlh3 | msh3 | loss_loss | 13 | 3.265 | 0.0010 | 0.008996 | 2 | 0.292 | 1 |
| dna_repair_mmr | mlh3 | exo1 | loss_loss | 13 | 2.67 | 0.0010 | 0.008996 | 1 | 0.1975 | 1 |
| dna_repair_mmr | pms2 | msh1 | loss_loss | 11 | 3.969 | 0.0045 | 0.03598 | 0 | 0.4215 | 1 |
| dna_repair_mmr | pms2 | msh2 | loss_loss | 15 | 1.46 | 0.0005 | 0.005536 | 1 | 0.1805 | 1 |
| dna_repair_mmr | pms2 | msh3 | loss_loss | 12 | 2.164 | 0.0005 | 0.005536 | 1 | 0.2545 | 1 |
| dna_repair_mmr | pms2 | exo1 | loss_loss | 12 | 1.439 | 0.0005 | 0.005536 | 0 | 0.097 | 1 |
| dna_repair_mmr | msh1 | msh2 | loss_loss | 11 | 3.699 | 0.0055 | 0.04166 | 0 | 0.37 | 1 |
| dna_repair_mmr | msh1 | msh3 | loss_loss | 16 | 5.892 | 0.0010 | 0.008996 | 1 | 0.622 | 1 |
| dna_repair_mmr | msh2 | msh3 | loss_loss | 12 | 2.095 | 0.0005 | 0.005536 | 1 | 0.248 | 1 |
| dna_repair_mmr | msh2 | exo1 | loss_loss | 11 | 1.329 | 0.0005 | 0.005536 | 0 | 0.0985 | 1 |
| dna_repair_mmr | msh3 | exo1 | loss_loss | 11 | 2.159 | 0.0005 | 0.005536 | 0 | 0.146 | 1 |
| dna_repair_ner | rad16_ggr | xpb | loss_loss | 5 | 0.268 | 0.0005 | 0.007496 | 0 | 0.019 | 1 |
| dna_repair_ner | rad16_ggr | ercc1 | loss_loss | 7 | 1.13 | 0.0005 | 0.007496 | 0 | 0.039 | 1 |
| dna_repair_ner | rad16_ggr | xpf | loss_loss | 16 | 2.347 | 0.0005 | 0.007496 | 0 | 0.2445 | 1 |
| dna_repair_ner | xpb | ercc1 | loss_loss | 3 | 0.285 | 0.0015 | 0.01285 | 0 | 0.0065 | 1 |
| dna_repair_ner | xpb | xpf | loss_loss | 7 | 0.5305 | 0.0005 | 0.007496 | 0 | 0.04 | 1 |
| dna_repair_ner | xpd | ercc1 | gain_gain | 7 | 0.368 | 0.0015 | 0.01285 | 1 | 0.0315 | 1 |
| dna_repair_ner | ercc1 | xpf | loss_loss | 9 | 2.17 | 0.0015 | 0.01285 | 0 | 0.088 | 1 |
| dna_repair_nhej | ku70 | ku80 | loss_loss | 15 | 2.007 | 0.0005 | 0.001999 | 3 | 0.23 | 0.009995 |
| dna_repair_tls | rad5 | rad6 | gain_gain | 8 | 0.488 | 0.0040 | 0.03198 | 0 | 0.035 | 1 |
| dna_repair_tls | polh | polk | loss_loss | 13 | 1.692 | 0.0005 | 0.006663 | 0 | 0.152 | 1 |
| dna_repair_tls | polh | rev1 | loss_loss | 9 | 1.296 | 0.0005 | 0.006663 | 0 | 0.0975 | 1 |
| dna_repair_tls | polk | rev1 | loss_loss | 14 | 2.631 | 0.0005 | 0.006663 | 0 | 0.2525 | 1 |
| dna_repair_tls | polk | rad6 | loss_loss | 10 | 2.666 | 0.0010 | 0.009995 | 1 | 0.15 | 1 |

*Pair-by-type rows = step pairs x 4 event types. "Rows with a null" = rows with a simulation null. q = BH over the rows of one module. Matched variant: `stationary_match0.1` = stationary root; `asr_match0.1` = root drawn from the reconstructed root probability (used for `nhej` and `tls`, section 6.4).*

*Observed and null mean = branches with the event in both steps, on all edges and on internal edges only. Source: `summary_pairs.tsv`, `null_summary.tsv`. N = 2,000 replicates, smallest possible p 0.0005.*

- **51 of 472 pair-by-type rows have q below 0.05 on all edges** (mmr 19 of 144, ber 18 of 112, ner 7 of 60, tls 5 of 40, sensing 1 of 12, nhej 1 of 4, hr 0 of 60, uv_direct 0 of 40). Before `xpg` was removed it was 55 of 496 (`ner` 11 of 84). 49 are co-losses and 2 are co-gains (`xpd` with `ercc1`; `rad5` with `rad6`). No gain/loss or loss/gain row has q below 0.05. The 4 `ner` hits that involved `xpg` (`rad16_ggr`, `xpb`, `ercc1`, `xpf` with `xpg`) are gone; the other 7 `ner` hits are the same pairs as before, with q between 0.0075 and 0.0129 (before 0.0052 to 0.0496).
- **On internal edges, 0 of 50 hits in the 7 modules other than `nhej` have q below 0.05** (these 7 modules have more than 4 tests); observed internal co-losses are 0 to 3 per pair. In `nhej`, `ku70` with `ku80` has 3 internal co-losses against a null mean of 0.23 (q 0.01, 4 tests, `asr_match0.1` null). So almost all of the shared losses sit on tip edges, where one incomplete or divergent genome can lose several steps at once.
- **Reading trap: most of these pairs include a near-universal step.** The pairs `fen1`, `alka`, `ung`, `lig1`, `nthl1` in `ber` and `mlh1`, `pms2`, `msh2`, `msh3`, `exo1` in `mmr` are all at 89 to 97% prevalence; their co-losses are overlaps of absent tips. A shared technical cause (one low-quality genome set or a clade-wide divergence) gives the same pattern.
- **Reading trap: `nhej` and `tls` differ from the other modules.** They use the `asr_match0.1` null (root drawn from the reconstructed root probability) because the stationary root cannot produce a present-tip count near the observed one for `ku70` and `polk` (gain rate about 0). The stationary variant ran for these two modules and is a poor null for those steps. The choice is accepted by the owner (2026-11-29).
- The tree-blind permutation test gives q below 0.05 for 119 rows (`perm_q` in `summary_pairs.tsv`). It is too permissive on a tree and is not used.
- Pagel tests were not run.

### 6.5 Problems found

- **`xpg`: degenerate Mk fit; not modelled (owner decision 2026-11-29).** The ER rate is 3.0e8 and the ARD rates are 4.7e6 to 3.3e8 (AIC 2232.5 against 497.4). The reconstruction (0 gains, 56 losses, 7 uncertain; parsimony 41 changes) and the simulation null for `xpg` were not credible. `xpg` stays in the presence tables and the class heatmap tables. It is excluded from the gain/loss tables (shown as "not modelled: degenerate fit") and from all co-event pair tests. The old `ner` outputs with `xpg` are kept in `dna_repair_ner_withxpg/` and `dna_repair_ner_withxpg_null/` for audit; they are not used for the report. UNVERIFIED how to fix the fit (a rate bound was not tried).
- **Matched null failed for `nhej` and `tls`** with the stationary root (section 6.4). Jobs 32577991 and 32577997 stopped after 8 minutes; the asr-root rerun completed.
- **`dmc1`: 27 gains in the count table and 22 + 6 = 28 in the edge table (cause found).** The count table (`gainloss_counts.tsv`) comes from a fit on the tree pruned to the tips with data for `dmc1`; the edge table comes from a second fit on the common tree. In `hr` both trees have the same 1,609 tips, the same edges and the same branch lengths (checked in `dmc1_check.txt`). The ARD likelihood of `dmc1` is flat near the optimum: five repeated fits on the same tree give log-likelihood -747.2210 to -747.2217 and rates r01 0.4575 to 0.4603, r10 1.6427 to 1.6461. In 2 of 5 repeats on the step tree the count is 28 gains (321 uncertain becomes 318); in the other 3 it is 27. One branch sits near the 0.8 cutoff, and the optimiser start (`Ntrials` = 5 random starts) decides on which side it falls. So the difference is optimiser noise at the cutoff, not a bug in the edge table. The run-time seed of the original fits is not recorded, so the exact original pair of fits is not reproduced (UNVERIFIED). Effect: a gain or loss count can change by 1 between repeated fits; the other steps agree between the two tables by chance. The report table gives the count-table value (27) and the edge split (22/6), and notes this.
- A "gain" on a branch is the state change at that branch under the model. Gains near the root of a clade of absent tips depend on the 0.8 rule (uncertain branches are many: 5,453).


## 7. What would change this, and what was not done

**What would change the conclusions**

- A BUSCO or assembly-completeness filter on the tips. Most events are on tip edges. A filter was not applied for the earlier runs because the BFD BUSCO run used one lineage for every genome and the yeast classes score low as a group (owner decision of 2026-11-23, carried over). A test: rerun the 44 steps with tips below a cutoff set to NA, and see how many tip-edge losses remain.
- A second reference set or a tblastn check of absent genomes for the near-universal steps. If most absences in section 6.3 have a divergent copy, the loss counts fall.
- A second tree (ASTRAL consensus). Not run. The carotenoid run showed that the topologies differ (unrooted Robinson-Foulds 1,008 of 3,280).
- More replicates for `fancm` (74/100) and `chek1` (76/100): they sit near the 80% rule. 1,000 replicates would show whether they cross it. Not run.
- Second references for `rad59`, `fbh1` and `atl`, and references from other lineages for the one-reference steps (`mlh2`, `dun1`, others). Without them the targets are regions bounded by a few labelled leaves.
- Decoys for the 14 no-usable-decoy steps (for example UniProt searches with a lower HMM-coverage rule), so that these steps can be placed.

**Not done here**

- No bench test. No function call.
- No tblastn absence check for any step; no gene model check; no assembly check.
- No gain/loss for the 35 family-present steps and for `blm`.
- No Pagel test; no parsimony or threshold-sensitivity summary; no ASTRAL tree; no BUSCO filter.
- No figures (no presence heatmap by class, no tree figure, no event count figure, no null figure). The earlier runs made them with `reports/melanin_myco_gainloss/figures/bin/fig_gainloss_*.R` and `reports/carotenoid/figures`.
- No test of the module grouping against a different grouping (for example BER and NER split by function).
- No check of `xpg` with bounded rates. No gain/loss for `xpg`.
- Genus representative rule not checked (UNVERIFIED).
- The 987 genomes without protein files are not searched. Their absence is not tested.

**Owner decisions (2026-11-29, recorded) and what is still open**

1. `xpg`: not modelled; kept in presence and class heatmap tables; excluded from gain/loss and all pair tests (sections 6.4, 6.5).
2. Module grouping into 8 pathways: accepted as stated (section 6.1).
3. Ancestral-reconstruction root null (`asr_match0.1`) for `nhej` and `tls`: accepted. These two modules differ from the other six (section 6.4).
4. The near-universal steps stay in the main tables with a note (section 6.3).
5. `rad6` counts as a placed call; numbers and limits in section 2.
6. Exclusivity and stability rule wording: section 2.
7. Still open: whether to run the BUSCO-filter sensitivity, a figure set and the Pagel tests.

## 8. Methods and files

- **Calls:** `curation_scripts/dna_repair_gainloss/dr_calls.py`. Per genome: number of `assigned` proteins of `assigned.<step>.PROVISIONAL.tsv` (`results/step5/dna_repair_v3/<tree>/`; `rad6`: `results/step5/dna_repair/rad6/`). Protein id prefix to genome: first token before `_`, with the 6 aliases of `results/manifests/prefix_aliases.6rows.tsv`. Searched genomes: `results/search/dna_repair_full/searched.chunk*.tsv` (23,376, all status `searched`). Taxonomy: `Fungi_BFD_runs/tables/species.parquet`.
- **Labels:** `step_labels.b100.PROVISIONAL.tsv` (81 steps: 46 target, 35 family present), `b100_step_calls.PROVISIONAL.tsv`, `step_exclusive.PROVISIONAL.tsv`. Placement method: `2026-11-27-dna-repair-placement-results.md`, `2026-11-28-dna-repair-rebuild-18-trees.md`, `2026-11-28-dna-repair-bootstrap-100.md`, `2026-11-28-dna-repair-18-steps-uniprot-decoys.md`, `2026-11-27-dna-repair-27-steps-decoys.md` (all under `docs/superpowers/notes/`).
- **Gain and loss:** `results/gainloss/dna_repair/RUN.md` (commands, jobs, failures, versions). Scripts reused unchanged from the carotenoid and melanin/mycosporine runs: `bin/run_gainloss_roots.R`, `bin/gainloss_lib.R`, `bin/run_null_sim_models.R`, `bin/gainloss_null_models.R`, `bin/gainloss_null_lib.R`, `bin/summarise_null_models.R`, `bin/drop_phylum_calls.py`, `bin/prune_tree_tips.R`, `slurm/gainloss_*.sbatch`. Copied from the gainloss-melanin-myco branch (identical content): `bin/make_calls_table.py` (with `--prefix-aliases`), `bin/summarise_gainloss_set.py`, `tests/test_summarise_gainloss_set.py`. New: `curation_scripts/dna_repair_gainloss/{dr_calls.py, dr_gl_config.py, dr_gl_setup.sh, dr_gl_filter_steps.py, dr_report_tables.py, dr_gl_drop_step.py (module folder without xpg), dr_gl_tables.py (section 6 tables), dr_dmc1_check.R}`. The `ner` module was rerun without `xpg` in `dna_repair_ner/` and `dna_repair_ner_null/` (jobs 32590651 for ASR; 32590658 stationary and 32590659 matched, 4 x 500 replicates each; partition intel, 1-2 CPUs). Old `ner` outputs: `dna_repair_ner_withxpg/`, `dna_repair_ner_withxpg_null/`. Section 6 tables come from `results/gainloss/dna_repair/report_tables/` (`gl_steps.tsv`, `gl_pairs_sig.tsv`, `gl_bh_families.tsv`, `gl_bh_ner_before_after.tsv`, `gl_totals.tsv`).
- **Result files** (`results/gainloss/dna_repair/`): `calls_all_genomes/` (`genome_step_copies.tsv.zst`, `step_calls_summary.tsv`, `family_present_steps.tsv`, `step_module.tsv`, `presence_by_class.tsv`, `presence_by_class_wide.tsv`, `class_cut_report.tsv`); per module `<module>/` (`calls.tsv`, `gainloss_counts.tsv`, `co_events.tsv`, `edge_events_primary.tsv`, `summary_steps.tsv`, `summary_pairs.tsv`, `steps_modelled_check.tsv`) and `<module>_null/` (`null_summary.tsv`, `null_step_diagnostics.tsv`, `sim_params.tsv`, `observed_co_counts.tsv`).
- **Versions:** R 4.2.0, castor 1.7.10, phytools 1.2.0, ape 5.7.1, phangorn 2.10.0, Python 3.12.
- **Commits:** see `git log` of branch `pathway-census-dnarepair`.

