---
title: "Re-extraction and re-placement of the pigment trees (seqdb versus search file)"
subtitle: "Branch pathway-census-pigment-replace. PROVISIONAL. Trees not rebuilt."
date: 2026-11-27
---

Labels: MEASURED = computed from files named here. UNVERIFIED = not tested. PROPOSED = a choice. All results are PROVISIONAL. Nothing under `reports/` or `docs/` (other than this note) was changed. No push.

## 1. What was done

- Trees: carotenoid `ggpp_synthase`, `astaxanthin_synthase`; melanin L-DOPA `hppd_v2`, `tyrosinase_v2`; mycosporine `ddgs`, `omt_v2`. Extra tree: melanin DHN `ayg1` (it has 1 extraction failure; it is in the step5b worktree, not in `wt_melanin`, which holds only `pks_joint`).
- Tree files, models, clusters, representatives and clade files were copied unchanged (read only from `wt_realdata` and `wt_step5b`). The trees were NOT rebuilt. `ref.hmm` was rebuilt from the same `ref_set.trim.afa` (same length check as the original script).
- Candidate tables and searched manifests: `ggpp_floor150`, `astaxanthin_floor300` (from `wt_realdata`) and `melanin_myco_full` (from `wt_melanin`), copied to `results/search/`. The `proteins_path` of each genome comes from the `searched.chunk*.tsv` of that search. The six alias genomes use `prefix_aliases.tsv`.
- Extraction code (MEASURED): `step5_place.py extract --searched ... --alias ...` of the dnarepair worktree, commit 59f7bff (cherry-picked with its unit test `tests/test_step5_extract_searched.py`). The rm_place variant (`--proteins-manifest`, `--aliases`) was not used, because the owner named the searched manifests. One addition of mine: `--newer-than <search start>` (section 2), with a second unit test. 57 tests passed, 1 skipped (`test_step5_extract_searched.py`, `test_step5_place.py`).
- Placement: `epa-ng --filter-acc-lwr 0.999 --filter-max 10000` on the existing tree; `upo_place.py assign --min-lwr 0.5 --max-pendant 1.0`; `assign_steps.py --min-support 0.5`. These assign settings are the defaults of `step5_place.sbatch`, which the original runs used (MEASURED from the script; I did not find a different setting in the original job logs). The clade file is the `clade_members.tsv` of the original run (target rule unchanged).
- Control run (MEASURED design): for each tree, the OLD domains were placed again with the NEW epa-ng settings (`<tree>_ctrl`). This separates the effect of the epa-ng settings from the effect of the new sequences. Without it the before/after difference mixes both.
- Scripts: `analysis/pathway_census/curation_scripts/pigment_replace/` (`trees.tsv`, `setup.sh`, `submit.sh`, `replace.sbatch`, `compare.py`, `collate.py`, `note_tables.py`). Results (not in git, `results/` is ignored): `results/step5/pigment_replace/<tree>/`. Small tables are copied next to this note (`2026-11-27-pigment-replace-*.tsv`).
- Jobs: partition intel, 6 to 16 CPUs, 5 to 16 GB, `$SCRATCH`. List in `results/step5/pigment_replace/jobs.txt`. Elapsed (MEASURED, sacct): ddgs 14 min 54 s, omt_v2 17 min 33 s, ayg1 15 min 58 s, astaxanthin 7 min 2 s, hppd_v2 34 min 27 s, ggpp_synthase 1 h 16 min 28 s, tyrosinase_v2 42 min 5 s (parallel hmmalign, 6 CPUs; the serial run was cancelled after about 2 h in hmmalign). Extraction takes 15 to 30 min because it reads one gzip file per genome (up to 22,102 genomes). Several resubmissions were needed because of the group memory and CPU limits (`AssocGrpMemLimit`, `AssocGrpCpuLimit`); memory requests were lowered after the first finished jobs showed a maximum RSS of 0.5 to 0.8 GB.

## 2. Rule for genomes rewritten after the search (needs the owner)

MEASURED: the extraction code of 59f7bff reads the file that is on disk now. For a genome whose file was rewritten AFTER the search started, that is not the file the search read, and the older file is no longer on disk. With the file-only rule, `ddgs` had 9 new failures (all `hit_end_beyond_protein_length`, e.g. 410 > 283; list in `results/step5/pigment_replace/ddgs_fileonly_extract_failures.tsv`). I stopped those jobs.
PROPOSED rule (implemented as `--newer-than`): if the mtime of the protein file is later than the search start, read that genome from seqdb (dated 2026-11-06). The earlier check (note 2026-11-27-extraction-mismatch-pigment-trees) found that the hit ends of these rows fit the seqdb protein lengths (MEASURED there). Search starts (sacct): `ggpp_floor150` 2026-11-23 10:20:31; `astaxanthin_floor300` 2026-11-23 10:21:27; `melanin_myco_full` 2026-11-24 10:26:46.
MEASURED: no protein file of the 23,376 searched genomes has an mtime inside the search window (0 in each of the three searches). Files newer than the search start: 58 (ggpp, astaxanthin) and 53 (melanin_myco_full).
UNVERIFIED: that the older file equals seqdb for these genomes. The hit-end fit is a necessary test only.
Rows read from seqdb under this rule are in the table of section 3 (column "seqdb").

## 3. Results (MEASURED)

b = before (original run), ctrl = old domains with the new epa-ng settings, a = after (new domains, new settings). "In target" = our_clade is target and our_lwr >= 0.5. Genomes = locustag (alias prefix mapped to its locustag). Denominator for genomes: 23,376 searched genomes. For `astaxanthin_synthase` the target holds the 2 references only; all rows are decoy, outgroup or unassigned.

### Before and after per step

| Tree | Step | Rows | Placed (b / ctrl / a) | In target (b / ctrl / a) | Genomes with a protein in target (b / ctrl / a) | Labels before | Labels after |
|---|---|---|---|---|---|---|---|
| ggpp_synthase | ggpp_synthase | 52,479 | 52,474 / 52,474 / 52,479 | 31,243 / 31,260 / 31,296 | 21,933 / 21,943 / 21,958 | decoy=15444;target=31243;unassigned=5787 | decoy=15430;target=31296;unassigned=5753 |
| astaxanthin_synthase | astaxanthin_synthase | 4,459 | 4,459 / 4,459 / 4,459 | 0 / 0 / 0 | 0 / 0 / 0 | decoy=4288;outgroup=159;unassigned=12 | decoy=4288;outgroup=159;unassigned=12 |
| hppd_v2 | hppd | 20,103 | 20,098 / 20,098 / 20,103 | 20,083 / 20,097 / 20,102 | 16,830 / 16,842 / 16,846 | decoy=1;target=20083;unassigned=14 | decoy=1;target=20102 |
| tyrosinase_v2 | tyrosinase | 50,452 | 50,447 / 50,447 / 50,452 | 50,433 / 50,447 / 50,452 | 14,216 / 14,219 / 14,220 | target=50433;unassigned=14 | target=50452 |
| ddgs | ddgs | 8,866 | 8,865 / 8,865 / 8,866 | 8,864 / 8,864 / 8,866 | 8,760 / 8,760 / 8,762 | decoy=1;target=8864 | target=8866 |
| omt_v2 | omt | 14,441 | 14,439 / 14,439 / 14,441 | 11,730 / 11,730 / 11,733 | 10,446 / 10,446 / 10,449 | decoy=2703;target=11730;unassigned=6 | decoy=2702;target=11733;unassigned=6 |
| ayg1 | ayg1 | 11,836 | 11,835 / 11,835 / 11,836 | 11,835 / 11,835 / 11,836 | 8,525 / 8,525 / 8,526 | target=11835 | target=11836 |

### Extraction

| Tree | Rows | Extracted old | Failures old (cause) | Extracted new | Failures new | Genomes / rows read from seqdb (file newer than search) | Domains with a different sequence | Domains only in new |
|---|---|---|---|---|---|---|---|---|
| ggpp_synthase | 52,479 | 52,474 | 5 (bad_coordinates=3;id_not_in_protein_file=2) | 52,479 | 0 | 48 / 103 | 61 | 5 |
| astaxanthin_synthase | 4,459 | 4,459 | 0 () | 4,459 | 0 | 17 / 74 | 23 | 0 |
| hppd_v2 | 20,103 | 20,098 | 5 (bad_coordinates=2;protein_file_missing=3) | 20,103 | 0 | 27 / 28 | 27 | 5 |
| tyrosinase_v2 | 50,452 | 50,447 | 5 (protein_file_missing=5) | 50,452 | 0 | 30 / 126 | 23 | 5 |
| ddgs | 8,866 | 8,865 | 1 (protein_file_missing=1) | 8,866 | 0 | 14 / 14 | 3 | 1 |
| omt_v2 | 14,441 | 14,439 | 2 (protein_file_missing=2) | 14,441 | 0 | 11 / 11 | 4 | 2 |
| ayg1 | 11,836 | 11,835 | 1 (protein_file_missing=1) | 11,836 | 0 | 23 / 25 | 0 | 1 |

### Leaf sequence check

| Tree | BFD-id leaves of all leaves | Leaves that differ from the search file | New sequence places in another clade than its leaf | Leaf clade to new-sequence clade |
|---|---|---|---|---|
| ggpp_synthase | 300 of 375 | 32 | 21 | decoy->decoy=1;decoy->target=21;target->target=10 |
| astaxanthin_synthase | 90 of 108 | 23 | 0 | decoy->decoy=23 |
| hppd_v2 | 662 of 667 | 22 | 0 | target->target=22 |
| tyrosinase_v2 | 1000 of 1010 | 11 | 0 | target->target=11 |
| ddgs | 131 of 156 | 3 | 1 | decoy->target=1;target->target=2 |
| omt_v2 | 300 of 311 | 4 | 2 | decoy->decoy=2;decoy->target=2 |
| ayg1 | 264 of 283 | 0 | 0 |  |

Notes to the tables:

- Extraction failures after the fix: 0 in all seven trees. Before: ggpp_synthase 5 (3 `bad_coordinates`, 2 `id_not_in_protein_file`), hppd_v2 5 (3 `protein_file_missing`, 2 `bad_coordinates`), tyrosinase_v2 5 (`protein_file_missing`), ddgs 1, omt_v2 2, ayg1 1 (all `protein_file_missing`: genomes with a new protein id prefix). Cause classes of the old failures: new-prefix genome (alias; all `protein_file_missing`), and a protein id or length that differs between seqdb and the search file (`bad_coordinates`, `id_not_in_protein_file`). The 0 depends on the rule of section 2 (file-only rule: ddgs 9 failures).
- The "Domains only in new" column are the rows that failed before and extract now (equal to the old failures).
- Labels before to after, same protein: ggpp_synthase unassigned to target 32, decoy to target 16, unassigned to decoy 2; hppd_v2 unassigned to target 14; tyrosinase_v2 unassigned to target 14; ddgs decoy to target 1; omt_v2 decoy to target 2; astaxanthin_synthase and ayg1 none.
- Effect of the epa-ng settings alone (before to ctrl, same protein): ggpp_synthase 25 label changes, hppd_v2 14, tyrosinase_v2 14, others 0. Effect of the new sequences (ctrl to after): ggpp_synthase 32, ddgs 1, omt_v2 2, hppd_v2 0, tyrosinase_v2 0. So the 14 hppd_v2 and 14 tyrosinase_v2 label changes come from the epa-ng settings, not from the extraction.

### Genome-level step calls

Definition: a genome has the step if at least 1 of its proteins is in the target (our_clade target, our_lwr >= 0.5; `assign_steps` gives the same genome counts in every run). Full list with species and cause: `2026-11-27-pigment-replace-genome-changes.tsv`.

- No genome lost its call in any step (0 lost in 7 trees).
- ggpp_synthase: 21,933 to 21,958 genomes (+25). 10 come from the epa-ng settings (F37C41CB, F45D6EB2, F5A5E1F4, F751A26D, F7D2E210, F86B372C, F86E0DCA, FC399414, FDCCD568, FF46699E). 15 come from the new sequences (F13F4723, F1CE55E4, F2DC5960, F3D510C7, F4132733, F48E269F, F55592AB, F591A93A, F6610F88, F75533D7, F7CA19EC, FA70C60D, FB53F6ED, FCC698BD, FFD2D725).
- hppd (hppd_v2): 16,830 to 16,846 (+16). 12 from the settings (F12A8562, F18FE3D0, F2ADAE73, F2DC5960, F48E269F, F591A93A, F6610F88, F8031B74, FBF4BF29, FC399414, FCC698BD, FD729873). 4 from the extraction: F6D07108, F8B45790 and FE41F6C9 are alias (new-prefix) genomes that failed with \`protein_file_missing\` before; F75533D7 had a \`bad_coordinates\` failure before.
- tyrosinase (tyrosinase_v2): 14,216 to 14,220 (+4). 3 from the settings (F4132733, F5386186, F7D28424). 1 from the extraction (FE41F6C9).
- ddgs: 8,760 to 8,762 (+2): F2DC5960 (new sequence), FE41F6C9 (alias genome).
- omt: 10,446 to 10,449 (+3): F4132733, FADCCC61 (new sequences), FE41F6C9 (alias genome).
- ayg1: 8,525 to 8,526 (+1): FE41F6C9.
- astaxanthin_synthase: 0 to 0.
- The earlier note gave an upper bound of lost calls (ggpp 13, hppd 15, tyrosinase 8, ddgs 3, omt 1, ayg1 1). The re-placement found 0 lost calls. The earlier bound did not count gained calls.

### Reference, decoy and representative leaves (leaf_sequence_check)

MEASURED: leaves with a BFD protein id are representatives (and a few decoys cut from seqdb); named references and outgroups come from UniProt files and were not checked. Differing leaves (sequence in `ref_set.faa` is not the sequence cut from the search file): ggpp_synthase 32 of 300, astaxanthin_synthase 23 of 90, hppd_v2 22 of 662, tyrosinase_v2 11 of 1,000, ddgs 3 of 131, omt_v2 4 of 300, ayg1 0 of 264. These counts equal the counts of the earlier note (32, 23, 22, 11, 3, 4). All differing leaves are representatives. Per-leaf tables: `2026-11-27-pigment-replace-leaf-sequence-check.<tree>.tsv` (number of differing positions when the length is equal).
Test used (MEASURED): the new sequence of each differing leaf was placed as a query on the existing tree (every candidate row is a query, so each representative is one). I compared the clade of the new-sequence placement with the clade of its own leaf in `clade_members.tsv`.

- hppd_v2 22 and tyrosinase_v2 11: target leaf, new sequence also in target. No clade change. astaxanthin_synthase 23: decoy leaf, new sequence decoy. No change.
- ggpp_synthase: 10 target leaves stay target. 21 of 32 are decoy-clade leaves whose new sequence places in the target (support 0.999 to 1.000); 1 stays decoy. 
- ddgs: 1 of 3 (F2DC5960_008676-T1, decoy leaf, 404 of 430 positions differ, new sequence in target). omt_v2: 2 of 4 (F4132733_002485-T1, FADCCC61_005545-T1; decoy leaves, new sequence in target).
- Reading: in these 24 cases (21 + 1 + 2) the old leaf is a different protein than the hit (the protein id was reused in a rewritten annotation), and the correct protein would sit in the target. UNVERIFIED: whether a tree rebuilt with the correct leaves would change the target boundary or any call. A query placement does not show how the topology changes when the leaf is in the tree. I did not rebuild.
- Totals: 95 differing leaves in 7 trees. 24 would sit in another clade (21 ggpp_synthase, 1 ddgs, 2 omt_v2); 71 stay in the clade of their leaf. For the 71, a clade move is not expected from this test. UNVERIFIED.

## 4. Not done

- Trees not rebuilt. Reports, `docs/`, and `REPORT.md` files not changed.
- The other carotenoid, DHN and L-DOPA trees were not re-placed. The earlier note found 0 rows from genomes rewritten before the search for them (MEASURED there). Rows from genomes rewritten after the search carry the seqdb sequence, which is what this note uses for them as well.
- The older protein files that the search read (for the genomes rewritten after the search start) are not on disk. The rule of section 2 is a proxy.
- The 24-genome gap of the earlier note (135 versus 105 genomes) was not resolved.
- Bootstrap stability of the trees was not recomputed.
