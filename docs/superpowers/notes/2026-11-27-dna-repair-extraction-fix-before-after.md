---
title: "DNA repair placement: extraction from the protein file the search used, before and after"
subtitle: "PROVISIONAL. 18 trees re-extracted and re-placed on their existing tree files. 781 extraction failures become 0. No label changes."
date: 2026-11-27
author: "Stajich Lab (curation agent, branch pathway-census-dnarepair)"
---

::: {.callout-important}
## Status and limits

- All results are PROVISIONAL. Labels: MEASURED = read from a file or log named here; PROPOSED = a choice; UNVERIFIED = not checked.
- The trees were **not rebuilt** (owner decision). Only the extraction, the placement, the assignment and the stability check were run again. The tree files, the bootstrap trees and the clade files are those of the first run.
- **1,450 of the 6,026 representative leaves (24.1%) of the 18 trees have a different domain sequence in the fixed extraction than the sequence that is in the tree** (section 4). The leaves, the alignments and the trees come from the old extraction. UNVERIFIED how much a rebuilt tree would change the targets.
- Old results are kept: `results/step5/dna_repair/` (first run, `seqdb` extraction) and the `*.seqdb_extraction.PROVISIONAL.tsv` copies of the step tables. New results: `results/step5/dna_repair_v2/`.
:::

## 1. The fix (MEASURED)

Cause (from `2026-11-27-extraction-failures-check.md`, read only): the search read the protein files in `proteins_path` of the chunk manifest (`genome_annotation/*/predict_results/`). The extraction read `seqdb/proteins/`. The two differ for 135 genomes.

Change in this branch (`bin/step5_place.py`, `slurm/extract_only.sbatch`). **Update 2026-11-30:** this branch first used `extract --searched <searched.chunk*.tsv> --alias <aliases>` and the cause `hit_end_beyond_protein_length`. After the merge of main (PR #34) it uses `extract --proteins-manifest <chunk_manifest.size1000.tsv.zst> --aliases <prefix_aliases.6rows.tsv>` (`PC_MANIFEST`, `PC_ALIASES` in `extract_only.sbatch`) and the cause `hit_end_exceeds_protein_length`. The manifest lists the same 23,376 paths as the `searched.chunk*.tsv` files (0 differences, checked 2026-11-30). The test is now `tests/test_step5_extract_manifest.py`. The text below keeps the original wording:

- (original) `extract --searched <searched.chunk*.tsv ...> --alias <prefix_aliases.6rows.tsv>` builds a map prefix to `proteins_path` from the files the search wrote (23,376 genomes; all paths exist; the full search and the floor pass 2 list the same path for every genome, 0 differences). The 6 alias prefixes use the path of their locustag.
- Each protein is read by streaming the file the search scored.
- Failures are logged by cause: `protein_file_missing`, `no_protein_file_listed_for_prefix`, `id_not_in_protein_file`, `hit_end_beyond_protein_length:<hit end>><length>`, `bad_coordinates`.
- The check "hit end at most the protein length" is a failure cause, not a clamp.
- Test (original, removed): `tests/test_step5_extract_searched.py` (map, alias, 4 failure causes, 2 successes). With `tests/test_step5_place.py`: 56 passed, 1 skipped.

## 2. Re-extraction and re-placement (MEASURED)

| Item | Value |
|---|---|
| Extraction failures, before | 781 of 1,120,310 rows (18 trees) |
| Extraction failures, after | **0 of 1,120,310 rows** (`extract_summary.json` of each of the 18 trees: `"failures": 0`) |
| Domains extracted | 1,120,310 |
| Extraction time | 15 to 30 min per tree (4 CPUs; 20 jobs in parallel; before: 4.5 to 8.4 min from seqdb) |
| Placement (8 CPUs) | 1 min 06 s (mgmt_atl) to 51 min 08 s (pikk); muts 30 min 08 s; snf2 25 min 39 s. MaxRSS as before (0.4 to 4.3 GB) |
| Stability | rerun for all 18 trees (`dr_v2_stab.sh`). The bootstrap trees and the refs are unchanged, so the stability files are identical to the first run |
| Re-submitted | rad52, udg, mgmt_atl and uvrd were submitted twice: the first job failed at the report stage because `clusters.tsv.zst` was not yet copied into the v2 folder (my error). The second job completed. No other failure |

The `clusters.tsv.zst` of each v2 folder is copied from the first run (the clustering of the old domains). It is used only by the report stage. The clustering was not repeated.

## 3. Before and after per step (MEASURED, `dna_repair_v2/before_after.PROVISIONAL.tsv`)

Totals over the 53 steps with a clade (chek2 has none): rows in the target 954,724 before, 957,047 after (+2,323, +0.24% of the rows of these steps). Genomes with a protein in the target, summed over steps: 915,170 before, 917,306 after. Not extracted (sum over the steps): 732 before, 0 after (781 failures in total; the 49 rows not in this sum belong to steps without a clade, mainly chek2; UNVERIFIED which).

**Labels: 0 of 54 steps change.** 46 `target`, 8 `family present`, 2 with the unstable-leaf-set flag (msh2, xpd). The same 8 steps are `family present`: rad52, srs2, lig4, mgmt, chek2, rad59, fbh1, atl.

Largest changes in the share of rows in the target: `mutyh` +1.01 points (3,130 to 3,162 of 3,162), `polk` +0.45, `pms2` +0.44, `rad59` -0.05 (7,199 to 7,191).

Per step (rows; rows in target before and after; genomes with a protein in the target before and after; label):

| Tree | Step | Rows | In target before | In target after | Genomes before | Genomes after | Exclusive before | Exclusive after | Label |
|---|---|---|---|---|---|---|---|---|---|
| mutl | mlh1 | 22,571 | 22,485 | 22,571 | 21,885 | 21,959 | 22,485 | 22,571 | target |
| mutl | mlh2 | 16,600 | 8,121 | 8,127 | 7,941 | 7,947 | 8,121 | 8,127 | target |
| mutl | mlh3 | 55,482 | 12,368 | 12,373 | 12,011 | 12,029 | 12,368 | 12,373 | target |
| mutl | pms2 | 23,790 | 23,685 | 23,789 | 22,462 | 22,547 | 23,685 | 23,789 | target |
| muts | msh1 | 19,023 | 18,975 | 19,023 | 18,547 | 18,594 | 18,975 | 19,023 | target |
| muts | msh2 | 23,313 | 23,261 | 23,313 | 22,545 | 22,594 | 23,261 | 23,313 | target (flag) |
| muts | msh3 | 23,594 | 22,485 | 22,562 | 21,981 | 22,053 | 22,485 | 22,562 | target |
| muts | msh6 | 21,599 | 21,533 | 21,599 | 21,036 | 21,095 | 21,533 | 21,599 | target |
| reca | dmc1 | 10,899 | 10,836 | 10,881 | 10,381 | 10,421 | 10,836 | 10,881 | target |
| reca | rad51 | 20,065 | 18,502 | 18,538 | 18,056 | 18,092 | 18,502 | 18,538 | target |
| reca | rad55 | 29,243 | 18,196 | 18,203 | 17,188 | 17,196 | 18,196 | 18,203 | target |
| reca | rad57 | 16,624 | 16,585 | 16,624 | 16,152 | 16,189 | 16,585 | 16,624 | target |
| rad52 | rad52 | 22,321 | 22,313 | 22,321 | 21,558 | 21,565 | 19,237 | 19,277 | family present |
| rad52 | rad59 | 16,267 | 7,199 | 7,191 | 6,835 | 6,827 | 0 | 0 | family present |
| snf2 | csb | 18,346 | 18,310 | 18,346 | 17,898 | 17,931 | 18,310 | 18,346 | target |
| snf2 | rad16_ggr | 23,658 | 23,568 | 23,651 | 22,699 | 22,779 | 23,568 | 23,651 | target |
| snf2 | rad5 | 21,237 | 21,165 | 21,237 | 20,643 | 20,711 | 21,165 | 21,237 | target |
| snf2 | rad54 | 22,420 | 22,331 | 22,420 | 21,834 | 21,919 | 22,331 | 22,420 | target |
| snf2 | rdh54 | 38,256 | 15,912 | 15,934 | 15,403 | 15,424 | 15,912 | 15,934 | target |
| uvrd | fbh1 | 12,865 | 1,921 | 1,929 | 1,756 | 1,764 | 0 | 0 | family present |
| uvrd | srs2 | 21,359 | 21,352 | 21,359 | 20,612 | 20,619 | 20,969 | 20,991 | family present |
| sf2hel | blm | 103 | 100 | 100 | 100 | 100 | 100 | 100 | target |
| sf2hel | fancm | 22,700 | 22,633 | 22,700 | 21,928 | 21,991 | 22,633 | 22,700 | target |
| sf2hel | xpb | 26,654 | 26,548 | 26,653 | 22,999 | 23,061 | 26,548 | 26,653 | target |
| sf2hel | xpd | 20,286 | 18,366 | 18,412 | 18,012 | 18,058 | 18,366 | 18,412 | target (flag) |
| photolyase | cpd_photolyase | 19,846 | 19,834 | 19,846 | 16,602 | 16,613 | 19,834 | 19,846 | target |
| photolyase | cry_dash | 23,295 | 11,774 | 11,792 | 10,981 | 10,999 | 11,774 | 11,792 | target |
| photolyase | photolyase_64 | 10,617 | 10,579 | 10,617 | 10,296 | 10,334 | 10,579 | 10,617 | target |
| xpg_nuc | exo1 | 24,354 | 24,332 | 24,353 | 22,104 | 22,124 | 24,332 | 24,353 | target |
| xpg_nuc | fen1 | 22,938 | 20,645 | 20,708 | 20,128 | 20,190 | 20,645 | 20,708 | target |
| xpg_nuc | xpg | 23,408 | 23,273 | 23,349 | 22,455 | 22,524 | 23,273 | 23,349 | target |
| ercc4 | ercc1 | 21,748 | 21,543 | 21,627 | 20,880 | 20,960 | 21,543 | 21,627 | target |
| ercc4 | mus81 | 14,431 | 14,408 | 14,431 | 14,116 | 14,139 | 14,408 | 14,431 | target |
| ercc4 | xpf | 22,646 | 22,568 | 22,646 | 21,847 | 21,920 | 22,568 | 22,646 | target |
| hhgpd | alka | 21,829 | 21,757 | 21,829 | 20,872 | 20,939 | 21,757 | 21,829 | target |
| hhgpd | mutyh | 3,162 | 3,130 | 3,162 | 3,031 | 3,059 | 3,130 | 3,162 | target |
| hhgpd | nthl1 | 23,925 | 23,843 | 23,925 | 21,439 | 21,514 | 23,843 | 23,925 | target |
| hhgpd | ogg1 | 20,312 | 20,243 | 20,312 | 19,709 | 19,771 | 20,243 | 20,312 | target |
| udg | tdg | 15,618 | 15,611 | 15,618 | 14,795 | 14,802 | 15,607 | 15,618 | target |
| udg | ung | 21,635 | 21,576 | 21,635 | 20,742 | 20,795 | 19,868 | 19,900 | target |
| ligase | lig1 | 22,369 | 22,288 | 22,369 | 21,729 | 21,806 | 22,286 | 22,369 | target |
| ligase | lig4 | 22,151 | 22,143 | 22,151 | 21,539 | 21,547 | 21,679 | 21,669 | family present |
| ku | ku70 | 22,776 | 22,741 | 22,776 | 22,068 | 22,100 | 22,681 | 22,726 | target |
| ku | ku80 | 22,597 | 22,550 | 22,596 | 21,709 | 21,750 | 22,507 | 22,576 | target |
| yfam | polh | 23,783 | 23,727 | 23,783 | 22,127 | 22,177 | 23,727 | 23,783 | target |
| yfam | polk | 16,767 | 16,692 | 16,767 | 16,157 | 16,228 | 16,692 | 16,767 | target |
| yfam | rev1 | 22,638 | 22,566 | 22,638 | 21,935 | 22,002 | 22,566 | 22,638 | target |
| chek | chek1 | 20,335 | 20,327 | 20,335 | 19,681 | 19,689 | 20,327 | 20,335 | target |
| chek | chek2 | 135,406 | no clade | no clade | | | | | family present |
| chek | dun1 | 48,424 | 5,549 | 5,555 | 5,328 | 5,334 | 5,549 | 5,555 | target |
| pikk | atm | 22,243 | 22,218 | 22,243 | 21,468 | 21,493 | 22,027 | 22,059 | target |
| pikk | atr | 21,771 | 21,727 | 21,771 | 21,135 | 21,178 | 18,813 | 18,842 | target |
| mgmt_atl | atl | 14,170 | 14,146 | 14,170 | 13,806 | 13,822 | 96 | 96 | family present |
| mgmt_atl | mgmt | 4,187 | 4,184 | 4,187 | 4,029 | 4,032 | 4,161 | 4,164 | family present |

Seven priority steps after the fix: `rdh54` 15,934 of 38,256 rows in target (41.7%), genomes 15,424 (66.0%); `mlh3` 12,373 of 55,482 (22.3%), genomes 12,029 (51.5%); `mlh2` 8,127 of 16,600 (49.0%), genomes 7,947 (34.0%); `cry_dash` 11,792 of 23,295 (50.6%), genomes 10,999 (47.1%); `dun1` 5,555 of 48,424 (11.5%), genomes 5,334 (22.8%); `fbh1` and `rad59` stay `family present` with 0 exclusive proteins.

## 4. Stability rule: label changes (owner item 3)

No step changes its label under the accepted rule (target if the target holds at most 90% of the leaves, exists in at least 80% of the 50 NNI trees, and at least 50% of its proteins are exclusive; flag if the median Jaccard is below 0.5). The stability numbers come from the unchanged bootstrap trees. The exclusive shares moved by less than 0.3 points. Step labels of all 81 steps: `results/step5/dna_repair_v2/step_labels.PROVISIONAL.tsv`. rad59, fbh1 and atl carry the note that a second reference would be needed. `step_calls.PROVISIONAL.tsv` has the column `flag_unstable_leaf_set` (True for msh2 and xpd) and the column `reason`.

## 5. Leaves from the old extraction (MEASURED, `leaf_sequence_check.PROVISIONAL.tsv`)

For each tree I compared the domain sequence of every representative leaf in the first run with the sequence in the fixed extraction.

| Tree | Representatives | With a different domain sequence |
|---|---|---|
| mutl | 400 | 65 |
| muts | 398 | 135 |
| reca | 400 | 95 |
| rad52 | 300 | 19 |
| snf2 | 500 | 180 |
| uvrd | 300 | 24 |
| sf2hel | 400 | 136 |
| photolyase | 300 | 69 |
| xpg_nuc | 299 | 106 |
| ercc4 | 300 | 58 |
| hhgpd | 400 | 103 |
| udg | 300 | 87 |
| ligase | 300 | 93 |
| ku | 300 | 37 |
| yfam | 300 | 72 |
| chek | 300 | 128 |
| pikk | 300 | 12 |
| mgmt_atl | 229 | 31 |
| all | 6,026 | 1,450 (24.1%) |

The reference leaves are unchanged (UniProt sequences). The placement queries are now the sequences the search scored. The tree leaves are not. A rebuild of the 18 trees is the clean fix (PROPOSED, about 18.5 h of 4 CPUs for the prepare jobs plus 50 bootstrap replicates each). It was not run.

## 6. Not done here

- No tree rebuild.
- No re-clustering for the v2 folders.
- The 781 failures were not individually analysed (another agent did that, read only).
