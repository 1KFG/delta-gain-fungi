# Extraction mismatch in the pigment trees (2026-11-27)

Status: read-only check. Nothing was rerun or edited. Not committed.
Labels: MEASURED = computed from files on 2026-11-27. UNVERIFIED = not tested.
Table: `2026-11-27-extraction-mismatch-pigment-trees.tsv` (one row per tree; `primary` = yes for the current version of each step; 61 tree folders, 26 primary).
Sources: carotenoid in `DeltaGain_Fungi_wt_realdata` (read only); melanin DHN in `DeltaGain_Fungi_wt_melanin`; melanin L-DOPA, mycosporine and the other DHN steps in `DeltaGain_Fungi_wt_step5b` (branch pathway-census-step5-other). The melanin worktree holds only `pks_joint`; the other steps are in the step5b worktree. The main repo has no step5 results.

## Summary

- MEASURED: the same mismatch exists in some pigment trees. It is not the same size as in DNA repair and ROS/metal, and it depends on WHEN the search ran.
- Reason: the extraction reads `seqdb/proteins` (all files dated 2026-11-06). The search read the genome_annotation file that was current at search time. A genome file that was rewritten BEFORE the search gives a real mismatch. A file rewritten AFTER the search does not (see section 2).
- Real mismatch (genome file newer than seqdb and older than the search start): the genome_annotation files rewritten 2026-11-22 14:00-16:59 (47 genomes). The melanin and mycosporine search started 2026-11-24 10:26. The ggpp and astaxanthin searches started 2026-11-23 10:20. The `carotenoid_full` search ended 2026-11-22 12:55, so it is before the rewrite.
- Trees with a real mismatch: carotenoid `ggpp_synthase` and `astaxanthin_synthase`; melanin L-DOPA `hppd_v2` and `tyrosinase_v2`; mycosporine `ddgs` and `omt_v2`; melanin DHN `ayg1` (one failure only).
- Trees with no real mismatch (0 rows from genomes rewritten before the search): all other carotenoid trees, melanin DHN `pks_joint`, `laccase_abr2`, `mco_abr1`, `scytalone_dehydratase_v2`, `t3hn_reductase`, `t4hn_reductase`; L-DOPA `asp_melanin_tyrosinase`, `aspulvinone_e_synthase`, `hmga`, `laccase_diphenol_v2` (the last four have 0 rows in any changed genome).

## 1. Changed genomes

MEASURED: I took the chunk manifest `chunk_manifest.size4000.tsv.zst` (23,376 genomes) and compared the mtime of `proteins_path` with the mtime of the seqdb file. 105 genomes are newer (2026-11-22: 47; 11-23: 1; 11-24: 4; 11-26: 53). All 90 non-new failing genomes of the earlier note are in this set (90 of 90).
UNVERIFIED: the earlier note has 135 genomes (129 plus the six new prefixes). I get 105 plus the six new-prefix genomes (not in this manifest, which holds the old prefix). I cannot explain the gap of 24. My counts below use the 105 and are therefore possibly low.
Control, MEASURED: 150 randomly chosen unchanged genomes (seed 1) were compared by full file. 150 of 150 are identical to seqdb.

## 2. Which version did each search read?

MEASURED: for every candidate row in a changed genome, I tested whether the hit end (`ali_to`) fits the protein length in seqdb and in the current genome file.

| Search (start-end) | Genome file date | Rows | Fit seqdb | Fit current file | Reading |
|---|---|---|---|---|---|
| carotenoid_full (11-22 12:27-12:55) | 11-22 | 796 | 796 | 356 | search read the seqdb version |
| carotenoid_full | 11-26 | 552 | 552 | 253 | same |
| ggpp_floor150 (11-23 10:20-10:40) | 11-22 | 81 | 46 (4 ids absent) | 81 | search read the new file |
| ggpp_floor150 | 11-26 | 97 | 97 | 38 | search read the seqdb version |
| astaxanthin_floor300 (11-23 10:21-10:45) | 11-22 | 28 | 8 | 28 | search read the new file |
| astaxanthin_floor300 | 11-26 | 74 | 74 | 32 | seqdb version |
| melanin_myco_full (11-24 10:26-12:14) | 11-22 | 76 | 44 (1 id absent) | 76 | search read the new file |
| melanin_myco_full | 11-26 | 360 | 360 | 146 | seqdb version |

The other carotenoid folders (`*_floor100/150/360`, 11-23 17:45) are filtered copies of `carotenoid_full` (`filter_summary.json`: input `results/search/carotenoid_full`), so they carry its search time. `pks_joint` candidates are derived from the melanin search; I used the melanin search time.
UNVERIFIED: "fits" is a necessary test only. It does not prove that the old file equals seqdb. The 0 failures in the 11-22 and 11-26 groups of the carotenoid_full trees support equality.

## 3. Counts per tree (primary trees; `rows` = candidate rows of the step)

Failures, by cause (c1 new-prefix genome, c2 id missing from seqdb file, e seqdb length shorter than hit end, d faidx stop after a missing id). Classification uses the same rules as the earlier note.

| Topic | Tree | Rows | Failed | c1 | c2 | e | d | Extracted, genome rewritten BEFORE search | of these differ from current-file cut | Extracted, genome rewritten AFTER search (stale, see sec. 4) | differ from current file |
|---|---|---|---|---|---|---|---|---|---|---|---|
| carotenoid | ggpp_synthase | 52,479 | 5 | 0 | 4 | 0 | 1 | 76 | 61 | 103 | 80 |
| carotenoid | astaxanthin_synthase | 4,459 | 0 | 0 | 0 | 0 | 0 | 28 | 23 | 74 | 73 |
| carotenoid | 9 other trees (acaa, cars_v2, cart, lycopene_cyclase_v2, phytoene_desaturase, phytoene_synthase_v2, tdh, tsp2, tsp3_v2) | 43,418 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 522 | 429 |
| melanin DHN | ayg1 | 11,836 | 1 | 1 | 0 | 0 | 0 | 0 | 0 | 25 | 24 |
| melanin DHN | pks_joint, laccase_abr2, mco_abr1, scytalone_dehydratase_v2, t3hn_reductase, t4hn_reductase | 41,777 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 111 | 96 |
| melanin L-DOPA | hppd_v2 | 20,103 | 5 | 3 | 1 | 1 | 0 | 34 | 27 | 28 | 26 |
| melanin L-DOPA | tyrosinase_v2 | 50,452 | 5 | 5 | 0 | 0 | 0 | 27 | 23 | 126 | 114 |
| melanin L-DOPA | asp_melanin_tyrosinase, aspulvinone_e_synthase, hmga, laccase_diphenol_v2 | 5,354 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| mycosporine | ddgs | 8,866 | 1 | 1 | 0 | 0 | 0 | 4 | 3 | 14 | 13 |
| mycosporine | omt_v2 | 14,441 | 2 | 2 | 0 | 0 | 0 | 5 | 4 | 11 | 10 |

Totals over primary trees (MEASURED; trees overlap in genomes but not in rows):
- Carotenoid, 11 trees: 106,356 rows; 5 failures (0.005%); 104 rows from genomes rewritten before the search, 84 differ (80.8%).
- Melanin DHN, 7 trees: 53,613 rows; 1 failure; 0 such rows.
- Melanin L-DOPA, 6 trees: 75,909 rows; 10 failures (0.013%); 61 such rows, 50 differ (82.0%).
- Mycosporine, 2 trees: 23,307 rows; 3 failures; 9 such rows, 7 differ (77.8%).
- Of the 19 failures in primary trees: c1 12, c2 5, e 1, d 1. Each c1 row is a protein of a new-prefix genome (FB9275E9 and others).
- The new-prefix genomes had no extracted row in any melanin or mycosporine tree. They were not searched under the new prefix in the carotenoid trees (the carotenoid_full search is older), so they do not fail there.
- Variant folders (`_allplace`, `_id50`, `_par`, `_epafilter`, superseded v1) share the same domain sets and counts. They are in the TSV with `primary` = no.

## 4. Stale domains (informational, not a tree error)

MEASURED: in genomes rewritten AFTER the search, 586 of 703 carotenoid rows, 120 of 136 DHN rows, 140 of 154 L-DOPA rows and 23 of 25 mycosporine rows differ from the same coordinates cut from the CURRENT genome file. The tree is consistent with what the search scored (section 2). The calls describe the older annotation. UNVERIFIED: whether the new annotation would change any call. The carotenoid 5-genome re-search (`carotenoid_5genomes_reannot`) found 0 genome-step presence changes for the 5 genomes with new ids.

## 5. Reference and decoy leaves

MEASURED: the tree leaf set `ref_set.faa` has leaves with BFD ids (representatives and decoys cut from seqdb). Named references are UniProt ids and are not from seqdb.
Leaves in changed genomes whose sequence is not a substring of the current genome file, by group:
- Rewritten before the search (real mismatch): ggpp_synthase 32 of 32; astaxanthin_synthase 23 of 23; hppd_v2 22 of 22; tyrosinase_v2 11 of 11; omt_v2 4 of 4; ddgs 3 of 3. Smaller counts in carotenoid trees whose search was earlier (acaa 2 of 3, cars 1 of 2, cart 1 of 1, phytoene_synthase_v2 3 of 3, tsp2 1 of 1, tsp3 1 of 1) are stale, not mismatch.
- Rewritten after the search: pks_joint 2 of 2, phytoene_synthase_v2 1 of 1, tyrosinase_v2 0 of 1: stale, not mismatch.
- Leaf totals for context (BFD-like leaves): ggpp 300, astaxanthin 90, hppd_v2 662, tyrosinase_v2 1,000, omt_v2 300, ddgs 131. So the affected leaves are 32 of 300, 23 of 90, 22 of 662, 11 of 1,000, 4 of 300, 3 of 131.
- UNVERIFIED: whether a changed leaf moves a clade call.

## 6. Genome-level calls that could change

Definition (MEASURED, from `assigned*.PROVISIONAL.tsv`): present = a genome with at least one protein labelled `assigned` in the step. "Could change" = present genomes in a rewritten-before-search genome where ALL assigned proteins have a differing domain, plus genomes with a failed protein and no assigned protein in the step. This is an upper bound for lost or new presence. Clade labels of single proteins may also change; I did not count that.

| Step (tree) | Genomes present | Present in a pre-search-rewritten genome | All assigned proteins differ | Failed, no call | Upper bound | Share of present |
|---|---|---|---|---|---|---|
| hppd (hppd_v2) | 16,830 | 18 | 11 | 4 | 15 | 0.09% |
| ggpp_synthase | 21,933 | 21 | 10 | 3 | 13 | 0.06% |
| tyrosinase (tyrosinase_v2) | 14,216 | 9 | 7 | 1 | 8 | 0.06% |
| ddgs | 8,760 | 3 | 2 | 1 | 3 | 0.03% |
| omt (omt_v2) | 10,446 | 0 | 0 | 1 | 1 | 0.01% |
| ayg1 | 8,525 | 0 | 0 | 1 | 1 | 0.01% |
| all other steps | | 0 | 0 | 0 | 0 | |

Denominator for whole-genome share: 23,376 genomes searched. `astaxanthin_synthase` and `cars` (v1) have 0 assigned proteins (no target clade call), so no presence call exists there to change. The steps most exposed are hppd, ggpp_synthase and tyrosinase. Exposure is small in genome counts. UNVERIFIED: this counts only genomes in my 105-genome list (the earlier note has 135) and only present genomes plus failed-without-call genomes. It does not count genomes that are absent now and would gain a hit.

## 7. Do the published reports state this?

- MEASURED: the live site (checked 2026-11-27 with a page fetch of `https://dgf.fungalgenomes.org/reports/`) has a carotenoid page (`pathway_carotenoid/index.html`), a pigments chapter and a pathway corpus page. None says that extraction reads seqdb while the search read other files. The pigments chapter says no gene census has been run. No melanin or mycosporine census page is on the site.
- MEASURED: the carotenoid report text in the report worktrees says "10,863 of 10,863 (0 extraction failures)" for phytoene_synthase. That is true. It does not mention seqdb or the rewritten files.
- MEASURED: the unpublished melanin and mycosporine REPORT.md files (worktrees `wt_rep_melanin`, `wt_rep_myco`) state the five re-annotated genomes and the lost rows (11 melanin rows, 3 mycosporine rows). They list the check of the "45 other genomes whose protein file changed" and "47 files newer than the genome table" as NOT done. They do not state the seqdb versus search-file mismatch, and do not state that domains in 47 genomes came from a different sequence.

## 8. Not done

- No rerun. No placement change was measured.
- 24-genome gap to the earlier list of 135 not resolved.
- Genomes outside the changed list were checked by a 150-genome sample only.
- Leaves from non-BFD sources were not checked (not from seqdb).
- Variant folders were counted in the TSV but not analysed separately.
