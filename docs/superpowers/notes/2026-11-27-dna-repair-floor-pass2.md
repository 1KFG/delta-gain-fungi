---
title: "DNA repair census, floor pass 2: blm, xpb and rad16_ggr searched below the rule floor"
subtitle: "PROVISIONAL. 3 HMMs, 23,376 genomes. Rows below the old floor are proposed-floor rows. The rule table is unchanged. No presence or absence call."
date: 2026-11-27
author: "Stajich Lab (curation agent, branch pathway-census-dnarepair)"
---

::: {.callout-important}
## Status and limits

- All results are PROVISIONAL. The 8 pathway files have `verified: false`. No reference has `verified: true`.
- Labels: MEASURED = read from a file or `sacct`. PROPOSED = a choice for the owner. UNVERIFIED = not checked.
- **The rule table was not changed.** `min_scores.combined.PROVISIONAL.tsv` still holds 733.4, 1280.8 and 935.9. All floors below are PROPOSED. The owner decides.
- Rows below the old floor are labelled "proposed-floor rows". They are in a new folder (`results/search/dna_repair_floor_pass2/`). They are not merged into the PROVISIONAL tables of `dna_repair_full/`.
- A hit is a search hit. It is not a step call. No tree placement and no tblastn check were run. No genome is called present or absent.
- Sibling overlap was measured against the pass 1 hits of the sibling steps (hits at the sibling's own rule floor). A sibling with a high floor (for example `rad5`, 668.2) has few pass 1 rows, so the overlap is a lower bound. UNVERIFIED how much is missed.
- 3 steps were checked. The other 78 steps were not re-examined.
:::

## 1. Why the floors are high (MEASURED)

Source: `results/step2/dna_repair_hr/leave_one_out.PROVISIONAL.tsv`, `results/step2/dna_repair_ner/leave_one_out.PROVISIONAL.tsv`, `results/step2/dna_repair_*/step_scores.PROVISIONAL.tsv`.

| Step | Refs | Species of refs | Full-HMM score of refs | Leave-one-out (LOO) scores | Rule floor | Best decoy (step 2) |
|---|---|---|---|---|---|---|
| `blm` | 4 | *S. cerevisiae*, *S. pombe*, *N. crassa*, *A. nidulans* (all Ascomycota) | 1734.2 to 2236.6 | 733.4 (Sgs1), 784.7, 805.6, 868.7 | 733.4 (lowest LOO) | 477.9 |
| `xpb` | 2 | *S. cerevisiae*, *S. pombe* | 1752.6 to 1885.4 | 1284.9, 1280.8 | 1280.8 (lowest LOO) | no decoy hit |
| `rad16_ggr` | 2 | *S. cerevisiae*, *S. pombe* | 1672.5 to 1832.3 | 937.3, 935.9 | 935.9 (lowest LOO) | 157.9 |

- The rule uses the lowest LOO score. The lowest LOO score is a fraction of the full-HMM score of the same held-out reference: `blm` 733.4 of 2213.7 (33%), `xpb` 1280.8 of 1752.6 (73%), `rad16_ggr` 935.9 of 1672.5 (56%).
- For `xpb` and `rad16_ggr` each LOO model is built from 1 sequence. The floor is the score of one yeast protein on a model of the other yeast protein. It is not a lower bound for other fungi. For `blm` the LOO models have 3 sequences, all Ascomycota.
- Pass 1 hits sit close to the floor. Median hit score against floor: `blm` 760.7 against 733.4, `xpb` 1517.9 against 1280.8, `rad16_ggr` 1220.8 against 935.9 (`summary/candidates_per_step.tsv` of the full search). The score distribution is cut at the floor.
- The pass 2 score histograms (section 3) show many rows just below each floor. This confirms that the floor cuts the score distribution of each HMM. It does not show that those rows are orthologs.
- Cause of the low LOO score of Sgs1 for `blm`: UNVERIFIED. No sequence analysis was done. The 4 refs are not a single clade and the lowest LOO belongs to one of them.

## 2. Best-decoy variant (MEASURED rescoring; PROPOSED floors)

I rescored all 500 reference and decoy sequences of the 8 pathways on the 3 HMMs (`hmmsearch -E 10`, best domain per target). File: `results/search/dna_repair_floor_pass2/step2_rescore/scores_on_three_hmms.PROVISIONAL.tsv`. The top scores equal the step 2 values (`max_decoy_score`: blm 477.9, rad16_ggr 157.9).

Decoy scores. The accession and name come from the decoy FASTA headers in `refs/dna_repair_*/decoys/`.

| Step | Decoy | Name in header | Score | Kept or dropped as a floor | Reason |
|---|---|---|---|---|---|
| `blm` | P15043 | RecQ, *E. coli* | 477.9 | DROPPED | Header: "ATP-dependent DNA helicase RecQ". RecQ is the founding member of the RecQ family. `blm` is the Sgs1/BLM branch of this family. It scores 14 times the next decoy. It is a family member, not an outgroup. |
| `blm` | Q05549 | HRQ1, *S. cerevisiae* | 20.6 | not a floor value | Header: "ATP-dependent helicase HRQ1". Hrq1 is a RecQ-like helicase (UNVERIFIED which sub-family). Its score is below the next decoy, so it does not change the floor. |
| `blm` | P24783 | DBP2, *S. cerevisiae* | 34.3 | KEPT, sets the floor | Header: "ATP-dependent RNA helicase DBP2". RNA helicase, not RecQ. |
| `xpb` | P40352 (Rad26), P32597 (Sth1), P06839 (Rad3/XPD) | | none scored at E <= 10 | none | None of the 3 decoys hits the `xpb` HMM. The best-decoy floor is undefined. No sibling reference of the 8 pathways (including `xpd`) scores at E <= 10 either. |
| `rad16_ggr` | P32849 (Rad5), P36607 (Rad8, *S. pombe*), Q08562 (Uls1) | | 157.9, 155.4, 152.7 | KEPT, none dropped | All three are SNF2-family relatives with Rad5-type ubiquitin ligase function in the headers. None is Rad16/XPF-associated. They are not Rad16 orthologs. |

Sibling references that score above the decoy floor of `rad16_ggr` (MEASURED, `sibling_cross_scores.PROVISIONAL.tsv` and my rescoring): the 4 `rad5` references score 175.5 (P0CQ66, *C. neoformans*), 168.8 (Q7S1P9, *N. crassa*), 157.9 and 155.4. A decoy-only rule gives 157.9. A rule that also counts sibling references would give 175.5.

PROPOSED floors by the owner's best-decoy variant (not applied):

| Step | Rule floor now | Best-decoy floor PROPOSED | Basis |
|---|---|---|---|
| `blm` | 733.4 | 34.3 | Highest decoy that is not a RecQ family member (Dbp2). |
| `xpb` | 1280.8 | none (undefined) | No decoy scores. The pass 2 run used the hmmsearch limit `-E 10`. |
| `rad16_ggr` | 935.9 | 157.9 (175.5 if sibling references are counted) | Highest decoy; none dropped. |

## 3. Pass 2 search (MEASURED)

Run: array 32502010, 4 tasks, 16 CPUs each, 38 to 43 min per task, all COMPLETED. Details: `results/search/dna_repair_floor_pass2/RUN.md`. 23,376 genomes searched, 244,453,517 proteins (equal to the full search). Reproduction check: at the old floor, pass 2 gives the pass 1 rows exactly (103, 6,285 and 9,173 rows).

### 3.1 Genomes with a hit, old floor against proposed floor

| Step | Floor | Rows | Genomes with a hit | Share of 23,376 | Rows per genome (max) | Label |
|---|---|---|---|---|---|---|
| `blm` | 733.4 (old) | 103 | 103 | 0.4% | 1.00 (1) | PROVISIONAL, pass 1 |
| `blm` | 34.3 | 147,686 | 23,286 | 99.6% | 6.34 (127) | proposed-floor rows |
| `xpb` | 1280.8 (old) | 6,285 | 6,066 | 25.9% | 1.04 (3) | PROVISIONAL, pass 1 |
| `xpb` | none (`-E 10`) | 29,620 | 23,109 | 98.9% | 1.28 (91) | proposed-floor rows |
| `rad16_ggr` | 935.9 (old) | 9,173 | 8,848 | 37.9% | 1.04 (3) | PROVISIONAL, pass 1 |
| `rad16_ggr` | 157.9 | 56,670 | 23,092 | 98.8% | 2.45 (33) | proposed-floor rows |
| `rad16_ggr` | 175.5 | 34,693 | 22,967 | 98.2% | 1.51 (28) | proposed-floor rows |

Genomes whose only hits are below the old floor (MEASURED, `summary/thresholds_and_siblings.txt`): `blm` 23,223 of 23,326 genomes with any pass 2 row; `xpb` 17,043; `rad16_ggr` 14,338.

### 3.2 Reading the proposed-floor rows (MEASURED counts; the reading is UNVERIFIED)

- **`blm` at 34.3:** the 147,686 rows have median score 39.4. The rows per genome is 6.34 with up to 127 in one genome. This is far more than the number of RecQ genes expected in a fungal genome. The rows are mostly other proteins (UNVERIFIED which; Dbp2, an RNA helicase, scored 34.3 as a decoy). The decoy rule gives a floor that does not isolate the family. There is no gap in the score histogram: rows fall steadily from 141,669 (20 to 30 bits) to 147 (500 to 733.4). Score alone does not choose a floor for `blm`.
- **`xpb` with no floor:** 29,620 rows. Rows at or above 100 bits: 26,654 in 23,061 genomes (98.7%). Below 100 bits 2,966 rows (histogram: 2,457 rows under 20 bits). The sibling overlap is 0 at or above 100 bits and nonzero only below 100 bits, with scores of 7 to 27 bits (225 proteins shared with `rdh54`, 117 with `rad16_ggr`, 91 with `rad54`, 45 with `csb`). Most rows (17,932) are in the 936 to 1281 range, just under the old floor. 24,840 rows (22,655 genomes, 96.9%) are at or above 733.4.
- **`rad16_ggr` at 157.9:** 56,670 rows; 14,664 of these proteins are also `rad5` pass 1 hits (MEASURED). At 175.5 the shared count falls to 6,401; at 250 it is 7; at 400 it is 0. The histogram has a low region between 250 and 500 bits (458 rows) with many rows below (87,947 at 100 to 157.9 and 33,012 at 157.9 to 250) and above (13,324 at 733.4 to 936). At or above 250 bits: 23,658 rows in 22,780 genomes (97.5%), 1.04 rows per genome.

Score histogram (rows per bin, MEASURED, `summary/summary.txt`):

| Score bin | `blm` | `xpb` | `rad16_ggr` |
|---|---|---|---|
| under 20 | not run (run threshold 20) | 2,457 | not run (run threshold 100) |
| 20 to 50 | 299,019 | 342 | not run |
| 50 to 100 | 27,271 | 167 | 0 |
| 100 to 157.9 | 4,282 | 299 | 87,947 |
| 157.9 to 250 | 1,264 | 260 | 33,012 |
| 250 to 500 | 1,019 | 786 | 458 |
| 500 to 733.4 | 147 | 469 | 703 |
| 733.4 to 936 | 94 | 634 | 13,324 |
| 936 to 1281 | 7 | 17,932 | 6,871 |
| 1281 and up | 2 | 6,274 | 2,302 |

Rows below the run threshold were not recorded (`blm` below 20, `rad16_ggr` below 100). `xpb` has no such cut except `-E 10`.

### 3.3 Overlap with sibling steps (MEASURED, proteins shared with pass 1 hits of the sibling)

| Step and floor | Sibling | Shared proteins | Sibling pass 1 proteins |
|---|---|---|---|
| `blm` at 34.3 | `fancm`, `srs2`, `fbh1`, `xpd`, `rad5` | 0 each | 12,865 (`srs2`), others in `candidates_per_step.tsv` |
| `blm` at 20 | `fancm` | 9 | |
| `blm` at 34.3 (any step) | `apex2` 5, `rev7` 2, `rpa1` 2, others 1 (8 steps) | at most 5 | |
| `xpb` at no floor | `xpd`, `xpf`, `xpc`, `rad5` | 0 each | |
| `xpb` at no floor | `rdh54` 225, `rad16_ggr` 117, `rad54` 91, `csb` 45 | all below 100 bits on the `xpb` HMM | 38,256; 9,173; 22,420; 18,346 |
| `xpb` at 100 or more | all 8 siblings tested | 0 | |
| `rad16_ggr` at 157.9 | `rad5` | 14,664 | 21,237 |
| `rad16_ggr` at 157.9 | `xpc`, `rad7_ggr`, `csb`, `rad54`, `rdh54`, `xpb`, `xpd` | 0 | |
| `rad16_ggr` at 100 (run threshold) | `rdh54` 1,414; `csb` 6 | | |

The user's sibling list: `blm` against `sgs1`, `srs2`-like steps. There is no `sgs1` step: `blm` is the Sgs1/BLM step. The RecQ-like and related steps tested here are `fancm`, `srs2` and `fbh1`. `rad16_ggr` against `rad4`/`xpc`: `xpc` has 0 shared proteins at all tested floors.

## 4. Options for the owner (PROPOSED, none applied)

The data support these statements. They are options, not calls.

1. **`xpb`:** a floor at 100 bits keeps 26,654 rows in 98.7% of genomes and removes all overlap with `rdh54`, `rad16_ggr`, `rad54` and `csb` (0 shared at or above 100). 100 is a value read from this sweep, not a rule value. The owner's best-decoy rule gives no value for `xpb`. A floor of 733.4 (the `blm` rule value, used only as a mark) would give 96.9%. Whether each such row is an XPB ortholog is UNVERIFIED.
2. **`rad16_ggr`:** a floor at 250 bits removes all but 7 of the shared `rad5` proteins and keeps 23,658 rows in 97.5% of genomes. The rule-based values (157.9 or 175.5) keep 14,664 or 6,401 proteins that are also `rad5` hits. 250 is read from the sweep, not from a decoy.
3. **`blm`:** no score gives a clean separation. At 100 bits: 6,815 rows in 14.7% of genomes (1.98 rows per genome, up to 55). At 250: 1,269 rows in 4.5%. At 500: 250 rows in 1.0%. At 733.4: 103 rows. Placement (step 5) is needed to choose a floor for `blm`. The best-decoy floor of 34.3 is not usable alone.
4. Under any of these, a hit is a candidate for placement. It is not a step call. Absence needs a tblastn check.

## 5. Not done here

- No placement (step 5). No tblastn absence check.
- No change to `min_scores.combined.PROVISIONAL.tsv`, to the step 2 tables or to the pass 1 search folder.
- The other 78 steps. Other steps with low shares (`alkb` 47.2%, `dmc1` 44.7%, `photolyase_64` 44.2%, `mgmt` 17.2%, `mutyh` 13.1%, `mpg` 0.08%) were not reviewed.
- The sibling overlap used pass 1 sibling hits only. A sibling re-search below its floor was not run.
- `mph1` is not in `step_pathway.tsv`. The `blm` overlap was tested against `fancm`, `srs2`, `fbh1`, `xpd` and `rad5` by name, and against all 81 steps in `summary/pass2.overlap.PROVISIONAL.tsv`.

## 6. Files

- Run folder: `analysis/pathway_census/results/search/dna_repair_floor_pass2/` (`RUN.md`, `run_thresholds.PROVISIONAL.tsv`, `searched.chunk*.tsv`, `summary/`, `step2_rescore/`). Candidate tables (about 15 MB) are not committed.
- Scripts: `analysis/pathway_census/curation_scripts/dna_repair/floor_pass2_summary.py`, `floor_pass2_thresholds.py`.
