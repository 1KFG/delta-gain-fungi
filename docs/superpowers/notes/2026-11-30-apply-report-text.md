# Scripts that apply the written report text (carotenoid, melanin, mycosporine)

Date: 2026-11-30. Status: PROVISIONAL. No REPORT.md file was edited. All dry runs were done on copies in `$SCRATCH` (`/scratch/jstajich/32501967/dry/`). Labels: MEASURED = output of the dry runs named here. UNVERIFIED = not tested.

## Limits to read first

- The scripts apply text that other notes wrote. They do not check that the numbers in that text are right. Only the carotenoid numbers were checked against result files, by `analysis/pathway_census/bin/build_gainloss_restore_note.py` when it wrote the restore note.
- The text of 11 items was written by this task, not copied from a note (list in section 6). The owner must read them.
- Five carotenoid figures are not redrawn. After the script runs, two captions are untrue until the figures are redrawn (section 5).
- The melanin report still has stale hand-written numbers that no note replaces (section 5). The script does not fix them.

## 1. Files

Folder `docs/superpowers/notes/2026-11-30-apply-report-text/` (in `wt_notes`).

| File | What it does |
|---|---|
| `apply_report_text.py` | One engine for all three reports. Reads a `*.pairs.json`, asserts, replaces, prints the diff and the stale-phrase check. |
| `carotenoid.pairs.json`, `melanin.pairs.json`, `mycosporine.pairs.json` | The old/new pairs and the stale-phrase list of each report. Checked in. |
| `make_pairs.py` | Builds the three JSON files. The carotenoid pairs are taken from the builder script of the restore note (same text). The melanin and mycosporine old texts are cut from the real report by anchors, so they are exact. |
| `apply_carotenoid.sh`, `apply_melanin.sh`, `apply_mycosporine.sh` | Wrappers with the default target file. Absolute paths only. |

Engine rules:

1. Every `apply` old text must occur exactly once in the target. If one does not, the script exits with code 2 and writes nothing.
2. No two replaced spans may overlap.
3. All replacements are made in one pass on the text in memory.
4. The script prints the number of replacements, a diff summary (`-U0`) and the stale-phrase check.
5. Default is a dry run. With `--write` the script first writes a backup `<file>.bak-<time>` next to the target and then the new file.
6. The exit code is 3 if a stale phrase is over its allowed count. The file is still written in that case (the phrases are a check, not a gate). Read the list.

`apply_melanin.sh` also regenerates the generated `<!-- BEGIN ... -->` blocks (command of the figures addendum, `make_report_tables.py` on `tables_relabel`). It does this on a scratch copy, applies the pairs to that copy, and copies the result over the real report only with `--write` and only if every assertion passed. The real report is never half edited.

## 2. How to run

```
D=/bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi_wt_notes/docs/superpowers/notes/2026-11-30-apply-report-text
$D/apply_carotenoid.sh            # dry run, target: wt_pigment reports/carotenoid/REPORT.md
$D/apply_melanin.sh               # dry run, target: wt_melanin reports/melanin/REPORT.md
$D/apply_mycosporine.sh           # dry run, target: wt_melanin reports/mycosporine/REPORT.md
# apply: add --write to each command
```

A second argument names another target file. For the melanin script set `PATHWAY_CENSUS=<analysis/pathway_census of the worktree>` if the target is a copy outside the worktree (the generator reads `results/` and `reports/melanin/tables_relabel/` there). `SCRATCH` must be set (it is, in a SLURM job).

Order for melanin: the block generator must run before the manual pairs, and must not run again afterwards (section 5, item M3). `apply_melanin.sh` does it in this order.

## 3. Which worktree each script targets

| Report | Target | Reason |
|---|---|---|
| carotenoid | `wt_pigment` (`pathway-census-pigment-replace`) `analysis/pathway_census/reports/carotenoid/REPORT.md` | The restore note and its results are on that branch. The `wt_melanin` copy has no top-callout re-check bullet, so the callout pairs would not apply there (not tested). |
| melanin | `wt_melanin` (`pathway-census-melanin-myco`, PR #22 branch) `reports/melanin/REPORT.md` | `tables_relabel/` and the generator inputs exist only there. The generator fails in `wt_pigment` (no `tables_relabel/`; MEASURED, `FileNotFoundError` in `make_report_tables.py`). |
| mycosporine | `wt_melanin` `reports/mycosporine/REPORT.md` | Same branch. |

The three scripts do not touch `wt_realdata`, `wt_gainloss_mm`, `wt_rm_place` or `wt_dnarepair`. The dry runs read only `wt_melanin` results (read only) and write only to `$SCRATCH`. `git status` of `wt_pigment` and `wt_melanin` was clean after the dry runs.

### The extra top bullet in the `wt_pigment` copies of melanin and mycosporine

MEASURED: the `wt_pigment` copies of `reports/melanin/REPORT.md` and `reports/mycosporine/REPORT.md` differ from the `wt_melanin` copies by one line each, the "Re-check of 2026-11-28" bullet of commit 33f6eae (`diff`: 1 added line per file, nothing else). `wt_melanin` does not contain 33f6eae.

Recommendation: do not apply the melanin and mycosporine scripts in `wt_pigment`. Two branches that rewrite the same callout lines will conflict at merge. Use one source of truth: after PR #22 merges, bring the melanin and mycosporine report files of `wt_pigment` to the merged version and then re-add the re-check bullet. Concretely:

1. Merge PR #22 (owner), then merge `main` into `pathway-census-pigment-replace` and resolve the two report files by taking the `main` version.
2. Re-insert the two re-check bullets (from commit 33f6eae) at the top of the callouts.
3. Run `apply_mycosporine.sh --write` on the `wt_pigment` file. The two `optional` pairs of `mycosporine.pairs.json` replace the stale rule sentence and the stale "read `omt` as family present" decision in that bullet. They are absent (and skipped) in `wt_melanin`. MEASURED on a `wt_pigment` copy: all 5 pairs apply.
4. The melanin re-check bullet has no stale rule sentence. It says "not yet applied to the sections below" in its header. No script pair covers that; edit it by hand (the other sections are updated by the relabel text).

The melanin script also applies to the `wt_pigment` copy without error (MEASURED: 55 of 55 pairs; the generator cannot run there), so the extra bullet does not collide with any pair. The merge conflict is the reason not to do it, not the pairs.

## 4. Dry-run results (MEASURED)

| Report | Target copy | Pairs | Replacements | Not applied | Diff | Stale phrases over limit |
|---|---|---:|---:|---|---|---:|
| carotenoid | copy of `wt_pigment` file (587 lines) | 51 | 50 | none (block 3, section 6d, is a "for the record, do not apply" pair: asserted once, not replaced) | 26 hunks, +52 / -52 lines, 587 lines after | 0 |
| melanin | copy of `wt_melanin` file (549 lines), after block regeneration | 55 | 55 | none | pairs only: 32 hunks, +62 / -60; with the regenerated blocks: 60 hunks, +124 / -102, 551 lines after | 0 |
| mycosporine | copy of `wt_melanin` file (370 lines) | 5 | 3 | 2 `optional` pairs (wt_pigment bullet) are absent, as designed | 2 hunks, +3 / -3 | 0 |
| mycosporine | copy of `wt_pigment` file (371 lines) | 5 | 5 | none | 2 hunks, +4 / -4 | 0 |

Other checks:

- The block regeneration on the scratch copy gives the same diff as `2026-11-30-melanin-report-blocks.diff` (compared line by line, headers excluded; MEASURED).
- Negative test: one old carotenoid text was changed in a copy. With `--write` the script printed `ASSERTION FAILED`, wrote nothing and left the file byte-identical (`cmp`).
- Write test on a copy: the backup was written next to the file, and the result equals the dry-run final text.
- Melanin on the unregenerated `wt_pigment` copy: the stale check flags six items (`1,897 (9.9)`, `1,897 (8.1)`, `| 5 |` in the collapse block, `10,992 of 23,376`, `14,439 of 23,376`, `9,232` twice). This confirms the check catches a missing regeneration.

Carotenoid pairs: the restore note says 50 pairs in 15 blocks. The script holds those 50 (49 applied, block 6d skipped) and adds 1 pair (top-callout header, section 6). The restore note's old texts all occurred exactly once in the current file.

### Final carotenoid callout

Read after a dry run (`$SCRATCH/dry/car.final.md`, line 11). The callout now carries: the net genome change (31 new ids, 6 missing ids, `UNVERIFIED` whether renamed), the exact-leaf-set result and the region result, the final three-term rule with the owner exceptions, `ggpp_synthase` as "target" again on the old tree (target 50.7% of the leaves, region in 100 of 100 trees, median Jaccard 0.70), the rebuilt tree failing term (a) and carrying the Jaccard flag, the note that figures 9, 10, 11, 13 and 13b were not redrawn, and the dagger rule. The stale phrases `read ggpp_synthase as "family present"`, `no genome lost`, `the exclusivity term was not tested`, `second term fails on all six` and `Owner decision, 2026-11-28` do not occur (0 hits each).

Three statements in that bullet are kept from the earlier text and are not replaced by any note. Check them by hand:

- "The epa-ng setting ... caused 10 of the 25 added genomes." The net change is now 31 added and 6 missing ids. The "10 of 25" was measured against the net 25. Whether it still holds for the 31 new ids is UNVERIFIED.
- "the new setting changed 7 of 42 earlier trees across the pigment reports and lost no genome." This is about the epa-ng setting on the other trees. The 6 missing ids belong to the `ggpp_synthase` re-cut, not to the epa-ng change. It is probably still correct, UNVERIFIED.
- "`ggpp_synthase` (21,933 to 21,943 genomes)" is the effect of the epa-ng setting alone, and stays correct next to the 21,958 of the re-cut.

## 5. Manual items (text that changes but has no exact replacement)

### Carotenoid

C1. Figure captions that are untrue until the figures are redrawn (MEASURED by reading the final text against the restore note, which says the figures still show the old `ggpp_synthase` numbers):

| Figure | Caption after the script | Image still shows | Untrue? |
|---|---|---|---|
| 10 (line 367) | "ER for `ggpp_synthase` by 0.5 AIC units" and "0 gains and 58 losses under both models" | 0.4 AIC units, 60 losses | yes |
| 11 (line 387) | "co-loss q 0.25 to 1.0" | q 0.28 to 1.0, and the co-event bars of the earlier run (4, 4, 3 branches) | yes |
| 9 (line 363) | no `ggpp_synthase` number | the fifth ring is the earlier calls (2 tips differ: F4132733, F7CA19EC) | no false number; the picture is out of date |
| 13 and 13b (line 424) | no number | null means, observed co-loss of `ggpp_synthase` (4, 4, 3) and p of the earlier run | no false number; the picture is out of date |
| 15 (section 6f, line 258) | "21,958 of 22,102" (Block 4) | the 21,933-genome file | yes (restore note Block 3 says the figure was not redrawn) |
| 7 and 8 (section 6d heatmaps) | callout says 21,933 genomes, not redrawn | 21,933 | no, the callout says it |

C2. Block 3 (section 6d) is "for the record only" in the restore note and is not replaced.
C3. The dagger sentence in the callout (extra, section 6). The clade-by-step heatmaps it describes are not embedded in the carotenoid REPORT.md (figures 7 and 8 are the presence heatmaps). No caption or legend in the report carries dagger text, so section 5 of the dagger note (legend, footnotes) has no place to go. The legend and footnote text is generated by the heatmap script; nothing to apply.
C4. The three kept statements of the callout (section 4).

### Melanin

M1. Hand-written numbers in section 6.3 that no note replaces (MEASURED: the regenerated tables disagree with this text): the bullets under "Counts that stand out" (Sordariomycetes "both" 850 of 1,613, Eurotiomycetes 425 of 742, and so on; "DHN only" classes; "Neither" list; Basidiomycota "960 of 1,655 L-DOPA only"; "both" is 0 now under the headline) and the Table 7d caption ("No group reaches 90 % in 'DHN only'", "largest DHN only share is Eurotiales, 15.2 %"). The regenerated `dominant` block now lists orders with 90% or more DHN only (for example Xylariales 161 of 163), so the caption is false. Recompute from `tables_relabel/four_class_by_*.tsv`. The relabel note gives only Ascomycota and Basidiomycota class numbers.
M2. Section 3 bullet "The 5 re-annotated genomes. 39,700 proteins in 5 genomes ..." (line 79 after the script): the sixth alias row F3547434 is not counted there. Needs a recount (not done). The section 8 line "BFD data fix for the five re-annotated genomes" is historical owner wording and is left (allowed by the stale check).
M3. The block generator hard-codes the Table 5 definitions (`D_any` "9 DHN steps", `L_route` "tyrosinase", ...) and does not know about the manual Table 2 rows (`mco_abr1` row, "(family present)" labels). The script patches these cells after the regeneration. A later run of `make_report_tables.py` on the report will undo them. Change the generator before anyone reruns it.
M4. Prose captions of tables and the sources still cite `tables/...` (the old tables folder; for example Table 3, 4, 5, 6, 7a to 7d, "MEASURED (`tables/step_presence_by_phylum.tsv`)"). The numbers now come from `tables_relabel/`. Only Table 8 was changed to `tables_relabel/`. Decide whether to change all citations or to replace `tables/` by the relabelled tables.
M5. `gl_melanin_dhn_v2_counts.png`: the relabel note says its subtitle line is cut at the right edge. Not fixed. The any-PKS co-event figure `gl_melanin_dhn_v2_anypks_coevents_null_matched.png` is not embedded in the report (the note names it, no caption text is given).
M6. Table 1 (the `steps` block) was not given family-present labels by any note. Only Table 2 got them (three rows: `ayg1`, `t4hn_reductase`, `tyrosinase`; the note names these three; `hppd` and `hmga` rows are not labelled).
M7. The heatmaps (fig4, fig4b) are not embedded in the melanin REPORT.md, so the dagger legend and footnote text of the dagger note has no place in it. The script writes the dagger rule into callout bullet 2 and into trap 1 (see section 6).
M8. Sections 9 and 10 beyond the one bullet fixed (strict route rule): checked by reading; nothing else with old counts was found, but this was a read, not a test.
M9. Figures 1, 2, 3 are already redrawn in `wt_melanin` (the files and the captions agree after the script). Not checked: the images themselves.

### Mycosporine

Y1. The relabel note says "Everything else in section 8 is unchanged". Nothing else to apply.
Y2. In the `wt_pigment` copy only: the re-check bullet's sentence "Sections 5 to 8 still use the old tree and were not redrawn." stays. It is still true of the text.

## 6. Text written by this task (not in a note; owner to read)

1. Carotenoid, top callout header: "Re-check of 2026-11-28 and re-run of 2026-11-30 (MEASURED, PROVISIONAL; the text of sections 1, 6f, 6g, 6h and 9 follows the re-run; the figures were not redrawn)".
2. Carotenoid, dagger sentence added to the heatmap sentence of Block 1: numbers from the dagger note, section 2.
3. Melanin callout bullet 2 and trap 1: the relabel text said "dagger in the heatmap" for `mco_abr1` and `laccase_diphenol`. The dagger rule of 2026-11-30 (second ruling) now gives daggers to four steps (`heptaketide_pks`, `t3hn_reductase`, `mco_abr1`, `laccase_diphenol`). I replaced the old wording by the rule and the four steps. The phrase "stay `target` by owner ruling" for `mco_abr1` and `laccase_diphenol` is kept from the relabel note.
4. Melanin section 5: "5 re-annotated genomes" changed to "6" in the section 5 first paragraph (the addendum lists four places; this fifth is the same alias file).
5. Melanin Table 8 caption: sentence on F3547434 and the file name `tables_relabel/reannotated_5_genomes.tsv, 6 rows` (derived from addendum section 4).
6. Melanin headline paragraph: caveat sentence from addendum section 3 (250 genomes, 215 + 35, no tyrosinase).
7. Melanin "Why `D_route` is small": the source prefix is changed to `genome_calls.mcoonly.tsv` (the relabel note says the new counts come from that file). UNVERIFIED in the note: the old 491 and 2,593.
8. Melanin Table 5 definition cells: nine pairs that change only the definition text (numbers come from the generator).
9. Melanin section 9 bullet: "finds 1 genome for the hexaketide route and 0 for the heptaketide route" (Table 5 `route_pks_hexaketide` is 1 now).
10. Mycosporine callout bullets 4 and 5: dagger sentences (`ddgs` dagger, `omt` no dagger, 81.3%) from the dagger note.
11. Mycosporine, `wt_pigment` only (optional pairs): the stability-rule sentence and the `omt` decision in the re-check bullet, written from the carotenoid restore text and the relabel note. No note states them as one block.

## 7. Stale phrases checked

Each report has a list in its `*.pairs.json` (key `stale`) with an allowed count. After a dry run, every list is at 0 over limit. Allowed leftovers (each explained in the file):

- carotenoid: `1,540 observed` once (the as-specified null sentence, kept by the restore note), `1,540 present` once (the Pagel bullet, kept), `28,094` once (the sentence that calls the old total wrong).
- melanin: `5 re-annotated genomes` once (section 3, item M2), `five re-annotated genomes` once (section 8), `read as "family present"` once (decision table row of 2026-11-24 for `hmga`), `The 5 re-annotated genomes.**` once (section 3), `9,232` once (the "earlier headline" sentence), `any of the 9 DHN steps (not placed)` once (`D_hit_any`).

Phrases from the task that have no hit in any of the three reports, so they are in the lists only as a guard: `Until a larger tree is tested`, `queries lie in the target` (old term (c) wording; 0 hits in the files before and after).

## 8. Problems

- The generated-block diff and the manual pairs depend on the order (section 2). Running the generator after the pairs undoes M3.
- The melanin script needs the `wt_melanin` results folder (read only) and `pandas` for the generator (`/rhome/jstajich/.local/lib/python3.12`). It ran in this session.
- The engine replaces text by exact match. A report line changed by someone else before the script runs will stop the script with exit code 2 and the pair id. Nothing is written in that case.
- Not tested: the scripts with `--write` on the real files (not allowed in this task). `--write` was tested on copies only.
- The carotenoid pairs are tied to the current `wt_pigment` file. If commit 33f6eae or 22b8fcf text changes, rerun `make_pairs.py` and the dry run.
