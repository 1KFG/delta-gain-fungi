---
title: "DNA repair placement: new UniProt decoys for the 18 steps that had no alignable curated decoy"
subtitle: "PROVISIONAL. 5 steps got at least 1 new alignable decoy, 4 got a tree, none got a usable target. All 18 stay family present."
date: 2026-11-28
author: "Stajich Lab (curation agent, branch pathway-census-dnarepair)"
---

::: {.callout-important}
## Status and limits

- All results are PROVISIONAL. Labels: MEASURED = read from a file or log named here; PROPOSED = a choice; UNVERIFIED = not checked. No abstract was read. `verified` stays false for every new decoy.
- Owner approval of 2026-11-28: fetch decoys from UniProt (reviewed entries; family or Pfam members that are not the step). Step references, HMMs and floors were not changed. The new decoys are in a separate folder (`results/step5/dna_repair3_decoys/`); nothing under `refs/` was changed.
- The decoy minimum (2 alignable decoys) and the alignability rule (best domain at least 10 bits and covering at least 0.5 of the step HMM) are unchanged.
- A target is a tree region. It is not an ortholog set.
:::

## 1. Method (MEASURED, `curation_scripts/dna_repair_placement/dr_fetch_decoys.py`)

For each step:

1. Fetch the reviewed UniProt entries of the Pfam ids of the step references (`fetch_family.py` of the ROS and metal work: all reviewed fungal entries and up to 300 reviewed non-fungal entries per Pfam; date 2026-11-27). `rad7_ggr` has no Pfam id shared by its references, so nothing was fetched.
2. Screen all entries on the step HMM (`screen_outgroups.py`: best domain at least 10 bits and covering at least 0.5 of the HMM).
3. Name filter (PROPOSED): drop entries whose gene or protein name contains a gene name of a reference (S. cerevisiae, S. pombe or human gene of the step; hyphens and case ignored) or an extra token of the step (`endo4`: endonuclease IV, nfo, apn1; `rpa1`: replication protein A, RPA70, RFA1; `mre11`: mre11, rad32; `rad50`; `rad23`). These entries are the same protein in another species, not a decoy. A first run without this filter had picked bacterial Nfo (`endo4`), RPA1 of Arabidopsis and nematodes (`rpa1`), RAD23A of mouse and cow (`rad23`), MRE11 of rice and nematode (`mre11`) and RAD50 of a nematode (`rad50`). These were dropped.
4. `select_family_leaves.py`: drop the references, the already listed decoys and every reference of an active step; drop entries that score at or above the step floor (they would be hits); take up to 3 fungal and 3 other entries (one per organism, evenly spaced score ranks). Cut the kept entries to the domain of the step HMM.
5. uniprot_checked (machine rule): true for every new decoy, because the entry is reviewed and was fetched with its own gene name and organism. verified: false. Table: `dna_repair3_decoys/new_decoys.provenance.PROVISIONAL.tsv`.

## 2. Result per step (MEASURED, `dna_repair3_decoys/new_decoys.summary.PROVISIONAL.tsv`)

Columns: entries fetched; entries that pass the alignability screen; entries dropped by the name filter (all entries, alignable or not); entries that pass the screen after the name filter; entries kept as new decoys (after the floor and reference exclusions and the cap).

| Step | Pfam ids | Fetched | Alignable | Dropped by name | Alignable after name filter | New decoys (ids) | Alignable count | Tree |
|---|---|---|---|---|---|---|---|---|
| apex2 | PF03372 | 220 | 5 | 6 | 0 | none | 0 | no |
| endo4 | PF01261 | 303 | 252 | 253 | 0 | none | 0 | no |
| tdp1 | PF06087 | 8 | 7 | 6 | 1 | none (1 entry at or above the floor or a reference) | 0 | no |
| alkb | PF13532 | 51 | 17 | 8 | 9 | Q5UQK2, B1PS76, Q13686 | 3 | yes |
| uvde | PF03851 | 21 | 2 | 2 | 0 | none | 0 | no |
| rad18 | PF02037, PF13923 | 267 | 11 | 14 | 0 | none | 0 | no |
| rad1 | PF02144 | 9 | 9 | 8 | 1 | none | 0 | no |
| rad17 | PF03215, PF25812 | 7 | 4 | 7 | 0 | none | 0 | no |
| rpa1 | PF01336, PF08646, PF16900 | 337 | 22 | 32 | 0 | none | 0 | no |
| topbp1 | PF00533 | 322 | 2 | 7 | 0 | none | 0 | no |
| parp | PF00533, PF00644, PF02877, PF05406 | 370 | 29 | 29 | 15 | Q9Y6F1, Q9FK91, Q0E0Q3 | 3 | yes |
| ddb1 | PF03178, PF10433, PF23726 | 71 | 34 | 17 | 17 | Q9UTT2, Q4WLI5, Q52E49, Q9W0M7, Q7RYR4, P0CR22 | 6 | yes |
| xpc | PF10403, PF10405 | 8 | 8 | 5 | 3 | none (3 entries at or above the floor or a reference) | 0 | no |
| rad23 | PF00240, PF00627, PF09280 | 420 | 14 | 15 | 1 | G5EFF7 | 1 (need 2) | no |
| rad7_ggr | none shared | 0 | 0 | 0 | 0 | none (no Pfam id, no fetch) | 0 | no |
| csa | PF00400 | 800 | 8 | 4 | 4 | A3LWH8, A6QX61 | 2 | yes |
| mre11 | PF00149, PF04152 | 372 | 16 | 21 | 1 | none (1 entry excluded) | 0 | no |
| rad50 | PF13476 | 86 | 12 | 29 | 0 | none | 0 | no |

Decoys added and why (from the UniProt records; MEASURED names, reading UNVERIFIED):

- `alkb`: Q13686 (ALKBH1, human; AlkB-family member that is not ALKBH2 or ALKBH3), Q5UQK2 (mimivirus protein R406, "Uncharacterized protein"), B1PS76 (Lolium latent virus ORF1, an RdRp-helicase polyprotein). The two viral entries have an AlkB-type domain by Pfam; whether they are good decoys is UNVERIFIED.
- `parp`: Q9Y6F1 (human PARP3), Q9FK91 (Arabidopsis PARP3), Q0E0Q3 (rice PARP3). PARP3 is a paralog of PARP1. All three are one orthology group.
- `ddb1`: Rse1/SF3B3 (spliceosome factor, the known paralog of DDB1): Q9UTT2 (S. pombe prp12), Q4WLI5 (A. fumigatus), Q52E49 (P. oryzae), Q7RYR4 (N. crassa), P0CR22 (C. deneoformans), Q9W0M7 (Drosophila Sf3b3).
- `csa`: A3LWH8 (Cmr1 of S. stipitis, WD40 DNA damage-binding protein), A6QX61 (Erb1 of H. mississippiense, WD40 ribosome biogenesis factor). Two WD40 proteins that are not CSA.
- `rad23`: G5EFF7 (ubiquilin of C. elegans). Only 1 alignable decoy: no tree.

The 13 steps with no new decoy (and `rad23` with 1) stay "family present". For `apex2`, `endo4`, `rpa1`, `mre11`, `rad50`, `tdp1` and `rad1` the family entries that align to the HMM are the same protein of other species. For `uvde`, `topbp1`, `rad17` the family entries mostly do not align to 0.5 of the HMM.

## 3. Trees for the 4 steps with at least 2 new decoys (MEASURED, `results/step5/dna_repair_dec/`)

Same method as the other trees (cap 300, step-stratified, gappy 0.9, raxml-ng, 50 NNI replicates where a clade exists). Extraction from the protein files the search used (0 failures). The pilot was `alkb` (smallest). Labelled leaves: the step references and the new decoys.

| Item | alkb (pilot) | parp | ddb1 | csa |
|---|---|---|---|---|
| Rows, genomes with a row | 11,516; 11,044 | 14,370; 12,874 | 14,442; 13,804 | 43,210; 20,834 |
| Clusters at 0.5 identity | 53 | 112 | 242 | 300 or more (cap reached) |
| Leaves | 59 (3 refs, 3 decoys, 53 reps) | 118 (3, 3, 112) | 250 (2, 6, 242) | 304 (2, 2, 300) |
| Prepare job | 58 s | 8 min 50 s | 46 min 34 s | 21 min 01 s |
| References isolated | no: the smallest side with the references (40 leaves) holds the decoys Q13686, Q5UQK2, B1PS76 | no: the smallest side (104 leaves) holds PARP3 decoys Q9Y6F1, Q9FK91, Q0E0Q3 | yes | yes |
| Target | none | none | 241 of 250 leaves (96.4%) | 241 of 304 leaves (79.3%) |
| Rows in target | n/a | n/a | 14,363 of 14,442 (99.5%) | 29,267 of 43,210 (67.7%) |
| Genomes with a protein in target | n/a | n/a | 13,794 of 23,376 (59.0%) | 19,773 of 23,376 (84.6%) |
| Exclusive share | n/a | n/a | 100% (single step) | 100% (single step) |
| NNI trees with target | n/a | n/a | 50 of 50 (median Jaccard 1.00, TBE 0.92) | 30 of 50 (60%; median Jaccard 0.55, TBE 0.59) |
| Label | family present (no target) | family present (no target) | family present (target above 90% of leaves) | family present (unstable target) |
| Usable | no | no | no | no |

Reading (MEASURED facts, interpretation UNVERIFIED): for `alkb` and `parp` the new decoys sit inside the clade of the references, so the tree does not separate the step from its paralogs. `ddb1`: the 6 Rse1 decoys form a small side (9 leaves); the other 241 leaves hold the 2 references and every sampled DDB1-like cluster, so the call "in the target" excludes only the Rse1 side. `csa`: the target exists in 60% of the replicates only.

## 4. Totals

- 18 steps: 5 steps with at least 1 new alignable decoy (alkb 3, parp 3, ddb1 6, csa 2, rad23 1), 4 trees built, 0 usable targets, 18 steps "family present".
- Decoy fetch: about 30 s per step. Prepare, extraction and placement of the 4 trees: see `results/step5/dna_repair_dec/` (`prepare_timing.txt` per tree).
- Together with the 9 steps of the 54-step trees and the steps `polx`, `rev7`, `rev3` and the 5 steps with no curated decoy, the steps with the label "family present" are listed in `dna_repair_v3/step_labels.PROVISIONAL.tsv` (81 steps: 46 target, 35 family present).

## 5. Open owner decisions

1. The 14 steps (13 without any new decoy, plus `rad23`) stay "family present". More decoys need either lower alignability (coverage under 0.5 of the HMM) or other sources.
2. Whether to accept `ddb1` (target 96% of the leaves) and `csa` (target in 60% of replicates) as "family present", as the rule gives.
3. Whether the two viral AlkB-domain decoys of `alkb` should be dropped (the tree has no target either way).

### Owner decisions of 2026-11-28 (PROVISIONAL)

- Decision 1: the 14 steps stay "family present" with the reason "no usable decoys under the accepted rule (>=10 bits, >=0.5 HMM coverage, min 2)".
- Decision 3: the two viral AlkB-domain decoys of `alkb` (Q5UQK2, B1PS76) are kept. They are of doubtful value (UNVERIFIED): Q5UQK2 is an uncharacterized mimivirus protein, and B1PS76 is an RdRp-helicase polyprotein of a plant virus. No check of their AlkB-type activity or alignment quality was done. See `2026-11-28-dna-repair-bootstrap-100.md`.
