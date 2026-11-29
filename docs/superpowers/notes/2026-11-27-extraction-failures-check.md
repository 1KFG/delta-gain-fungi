# Domain extraction failures: cause check (2026-11-27)

Status: read-only check. No worktree file was changed. Per-protein table: `2026-11-27-extraction-failures-check.tsv.zst` (1,065 rows, one per protein and tree).
Labels: MEASURED = computed from files on 2026-11-27. UNVERIFIED = not tested.

## Summary

- MEASURED: no failure is a short domain or a weak hit. All 1,065 failed rows have a hit of 46 to 2,922 aligned residues. The failure is in the sequence fetch, not in the domain.
- MEASURED: the cause is the sequence database `seqdb/proteins`, not the hits. The search read the files in `genome_annotation/*/predict_results/`. The extraction read `seqdb/proteins/`. The two differ for 135 genomes.
- MEASURED: the 135 genomes are those whose `genome_annotation` protein file is newer than its `seqdb` file (modified 2026-11-22 and 2026-11-26; seqdb files 2026-11-06). All 90 genomes (other than the six re-annotated ones) that have failures are in this set. 45 more genomes are in this set and have no failure (6 of the 45 are the six old prefixes).
- MEASURED: the failures are only the visible part. In the 129 changed genomes (135 minus the six old prefixes), most proteins that did extract have the wrong sequence. See section 4. UNVERIFIED: the effect on placement calls. I did not rerun any placement.

## 1. Cause classes

The extraction code is `bin/step5_place.py`, function `extract`. It writes only three reason texts: `protein_file_missing`, `id_not_in_protein_file`, `bad_coordinates`. Classes (a) and (b) of the request do not occur. Class (c) and (d) are split as follows.

| Class | Definition | How tested |
|---|---|---|
| c1 | Prefix is one of the six new prefixes. No seqdb file exists for it. | `seqdb/proteins/<sha1[:2]>/<prefix>.proteins.fa.gz` absent. The id is in the current genome protein file in all 390 cases. |
| c2 | Seqdb file exists. The id is not in its `.fai`. | `.fai` lookup. The id is in the current genome protein file in all 88 cases. |
| e | Id is in seqdb. The seqdb sequence is shorter than the hit end, so `cut_domain` stops. | Reason `bad_coordinates` with length > 0. Seqdb length differs from the current genome-file length in 365 of 365. The hit end fits the genome-file length in 321 of 321 where a hit row was found (44 had no length to compare). |
| d | Id is in seqdb and has no problem of its own. `samtools faidx` stopped at an earlier missing id (class c2) of the same genome and tree, and returned no later id. | All 222 have a c2 id in the same genome and tree. Mechanism tested on genome F75533D7: `faidx` with a missing id returns only the ids before it and then exits with "Failed to fetch". Order in the real call is the order of the candidate rows. |

Note: the reason text `bad_coordinates ... protein of length 0` (81 rows) is the c2 case. `faidx` returns an empty record for a missing id.

### Counts per tree (failures / rows_in_step)

| Tree | Failures | Rows in step | c1 | c2 | e | d |
|---|---|---|---|---|---|---|
| ros sod_joint | 18 | 64,046 | 10 | 2 | 0 | 6 |
| ros nrps_joint | 16 | 34,177 | 5 | 1 | 10 | 0 |
| ros p1b_joint | 63 | 66,944 | 14 | 3 | 44 | 2 |
| ros nox_joint | 148 | 248,282 | 41 | 15 | 26 | 66 |
| ros mco_joint | 13 | 47,232 | 11 | 2 | 0 | 0 |
| ros mco07_joint | 13 | 47,232 | 11 | 2 | 0 | 0 |
| ros mco_fet3 | 13 | 35,539 | 11 | 2 | 0 | 0 |
| dna chek | 188 | 180,217 | 40 | 15 | 38 | 95 |
| dna ercc4 | 34 | 58,825 | 17 | 1 | 16 | 0 |
| dna hhgpd | 52 | 69,228 | 18 | 9 | 14 | 11 |
| dna ku | 17 | 45,373 | 12 | 3 | 2 | 0 |
| dna ligase | 24 | 44,520 | 12 | 3 | 9 | 0 |
| dna mgmt_atl | 5 | 18,357 | 5 | 0 | 0 | 0 |
| dna mutl | 56 | 68,878 | 21 | 5 | 21 | 9 |
| dna muts | 50 | 86,523 | 24 | 2 | 14 | 10 |
| dna photolyase | 7 | 43,244 | 3 | 1 | 0 | 3 |
| dna pikk | 53 | 44,014 | 12 | 0 | 41 | 0 |
| dna rad52 | 10 | 27,073 | 8 | 2 | 0 | 0 |
| dna reca | 29 | 68,236 | 20 | 3 | 1 | 5 |
| dna sf2hel | 33 | 69,743 | 18 | 5 | 7 | 3 |
| dna snf2 | 81 | 101,734 | 28 | 3 | 43 | 7 |
| dna udg | 19 | 37,253 | 9 | 4 | 5 | 1 |
| dna uvrd | 10 | 23,204 | 7 | 0 | 3 | 0 |
| dna xpg_nuc | 78 | 70,700 | 19 | 2 | 55 | 2 |
| dna yfam | 35 | 63,188 | 14 | 3 | 16 | 2 |

Totals (MEASURED):
- DNA repair: 781 failures of 1,120,310 rows (0.07%): c1 287, c2 61, e 285, d 148. The 781 proteins are all different (no protein fails in two trees).
- ROS/metal, five trees (SOD 18, NRPS 16, P1B 63, NOX 148, MCO 13): 258 distinct proteins: c1 81, c2 23, e 80, d 74. The MCO 0.7 tree and the Fet3-only tree have the same 13 proteins as the MCO tree (284 rows if each tree is counted).
- The `not_extracted` column of `calls_per_step.tsv` equals the failure count for every step with a clade (73 step rows checked for DNA repair and ROS/metal; no difference). No protein is lost after extraction.
- All 13 MCO failures are `ferroxidase_fet3` rows (step with no clade). They do not affect the laccase and Abr1 calls (their `not_extracted` is 0). 37 of 63 P1B failures are `cu_atpase_p1b` and 7 of 16 NRPS failures are `nrps_ferrichrome_type` (both steps have no clade); the rest are in steps with a clade (`pca1_cd_atpase` 26, `nrps_fusarinine_type` 7, `nrps_coprinoferrin_type` 2).
- Out of scope, found while checking: `dna_repair/polx` (45 failures of 37,443) and `rad6` (6 of 22,714) are being built now. I did not classify them. UNVERIFIED that they have the same causes.

## 2. Re-annotated genomes (class c1)

MEASURED: the six new prefixes give 390 failures in the 18 DNA repair trees and the seven ROS/metal trees together (FB9275E9 96, FAD1592B 70, F7CB232C 58, F201F649 57, F317F9F5 56, F629B7B9 53). No row with a new prefix was extracted in any tree (0 rows in all `domain_coords.tsv`). All 390 ids are in the current protein file of the genome. The old prefixes have no failure, because the search used the new ids. So every hit of the six genomes is missing from every tree. This is a systematic gap, not a random loss. The new-prefix hits in the trees are counted, not placed.

## 3. Concentration

MEASURED:
- DNA repair: 91 genomes have failures (6 new prefix, 85 others). ROS/metal: 74 genomes (6 new, 68 others). Union over both: 96 genomes (6 new, 90 others).
- Largest single genomes, DNA repair: F8DF93D8 56, F1CE55E4 28, F19C9321 19. The six new prefixes have 44 to 52 each. In total 75 of 85 non-new DNA repair genomes have 2 or more failures.
- The 90 non-new genomes by phylum: Basidiomycota 34, Ascomycota 28, Mucoromycota 22, Chytridiomycota 6. Share of all genomes of the phylum in the table (24,363 rows): Mucoromycota 22 of 297 (7.4%), Chytridiomycota 6 of 90 (6.7%), Basidiomycota 34 of 3,333 (1.0%), Ascomycota 28 of 20,025 (0.14%). Failures concentrate in genomes that were re-run on 2026-11-22 and 2026-11-26, and these genomes are enriched in the early-diverging and Basidiomycota groups. I have not tested why those groups were re-run.

## 4. Wrong sequence in extracted domains (not a failure, found during the check)

MEASURED: for the 135 changed genomes, I compared each extracted domain (`domains.faa`) with the same coordinates cut from the current genome protein file (the file the search read).

| Set | Extracted rows in changed genomes | Same as searched-file cut | Different |
|---|---|---|---|
| DNA repair, 18 trees | 4,238 | 631 | 3,607 (85.1%) |
| ROS/metal, 5 trees (sod, nrps, p1b, nox, mco_joint) | 1,017 | 103 | 911 (89.6%); 3 ids not in the genome file |

For the 90 failing non-new genomes, full file comparison (seqdb vs genome file): 0 of 90 are identical; the median share of ids with an identical sequence is 3.9% (range 0 to 78%). Example: `F75533D7_005826-T1` is 324 aa in seqdb and 194 aa in the genome file. The genome-file sequence looks like a Cu/Zn SOD (by eye; I did not run hmmsearch because it is not on the PATH here). The seqdb sequence is another protein.
So in these genomes, domains were cut from a different protein than the one that hit. Those domains went into the alignments and into EPA-ng. UNVERIFIED: how many placement calls change. The 4,238 + 1,017 rows are 0.4% of the DNA repair rows and 0.2% of the ROS/metal rows (rows in the five trees: 460,681), but they are 100% of the rows for the genomes concerned. Fix choice is the owner's: point `extract` at the `proteins_path` of the chunk manifest (the file the search read), or rebuild seqdb for the 135 genomes, then rerun extraction and placement for the affected trees. I did not do either.

## 5. Are failed proteins at high scores?

MEASURED (max over steps of score divided by the step floor; floors from `step3/.../min_scores`):
- DNA repair: 181 of 781 failures (23.2%) are at 2x the floor or higher; 43 (5.5%) at 5x or higher; median 1.44; maximum 48.4.
- ROS/metal (284 rows): 100 (35.2%) at 2x or higher; 4 at 5x or higher; median 1.57; maximum 8.6.
- By cause, 2x or higher (DNA / ROS): c1 124 of 287 / 32 of 103; c2 13 of 61 / 12 of 27; e 35 of 285 / 18 of 80; d 9 of 148 / 38 of 74.
- Trees with many such rows: NOX 75 of 148; SOD 9 of 18; P1B 16 of 63; DNA repair snf2 34 of 81, sf2hel 19 of 33, ercc4 16 of 34, ku 12 of 17. MCO and NRPS: 0.
A systematic gap is possible and in the six re-annotated genomes it exists by construction (section 2). A part of the high-scoring rows are strong hits, for example ku 12 of 17. The floors differ between steps, so the ratio is not a measure of how true the hit is. UNVERIFIED: whether any of these proteins would change a clade label or a genome presence call. The count of genomes that lose their only hit in a tree was not computed.

## 6. Not done

- No rerun of extraction, placement or calls.
- polx and rad6 not classified.
- Genomes outside the 135 were not compared by sequence. I used file times only; a changed file with an older time would be missed. UNVERIFIED for the 23,271 other genomes.
- Floors for DNA repair come from `min_scores.combined.PROVISIONAL.tsv` (owner floors per the merged v2 note); I did not re-check each step against its candidate table.
