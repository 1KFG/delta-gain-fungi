# Melanin figures 1 to 4, section 6 blocks and the n 23,371 / 23,370 difference (addendum to 2026-11-29-melanin-myco-relabel.md)

Date: 2026-11-30. Status: PROVISIONAL. MEASURED unless marked UNVERIFIED. No REPORT.md file was edited.

## 1. Dagger in the melanin heatmaps (fig4 taxonomy order, fig4b tree order)

Owner ruling: remove the dagger from `mco_abr1`. Done in `reports/pigment_heatmap/copy_matrix_steps.tsv` (caveat cell emptied) and in the footnote of `reports/melanin/figures/bin/run_clade_step_heatmap.sh`. The two figures were regenerated and viewed.

Legend rule: "the target holds nearly all candidate proteins of the step". Candidate counts from the `call_target` and `candidates` columns of `results/step5/other_steps_summary*.tsv` (run named in brackets):

| step | candidates in target | share | dagger |
|---|---|---|---|
| `laccase_diphenol` (`laccase_diphenol_v2_allplace`) | 402 of 402 | 100% | kept (the only dagger) |
| `mco_abr1` after removal of the 254 Fet3 proteins | 1,664 of 1,918 | 86.8% | removed |
| `t3hn_reductase` (`t3hn_reductase`) | 2,236 of 2,240 | 99.8% | none before; none now |
| `scytalone_dehydratase` (`..._v2_allplace`) | 8,050 of 8,604 | 93.6% | none |
| `laccase_abr2` | 3,809 of 9,631 | 39.5% | none |
| `aspulvinone_e_synthase` (first run) | 83 of 168 | 49.4% | none |
| `asp_melanin_tyrosinase` (first run) | 42 of 2,471 | 1.7% | none |

PROBLEM for the owner: the legend has no numeric threshold. By the share of candidates alone `t3hn_reductase` (99.8%) and `scytalone_dehydratase` (93.6%) fit the legend text as well as `laccase_diphenol`. They never had a dagger, because the earlier rule was set by hand (REPORT section 0 listed `ayg1`, `mco_abr1`, `hmga`, `laccase_diphenol`, `tyrosinase`, `hppd`). I did not add daggers. UNVERIFIED: the PKS steps (no candidate count taken from the joint-tree files). Decide a threshold or keep the hand list.

Cell check (`reports/melanin/figures/bin/check_relabel_cells.py`, run from `reports/`): against HEAD (the relabel commit) 0 count differences and 0 label changes in melanin, melanin tree, mycosporine, carotenoid; 405 shown melanin cells equal `tables_mco_only/step_presence_by_class.tsv` (0 mismatches); 81 shown mycosporine cells equal `presence_by_class.tsv` (0 mismatches). Against the commit before the relabel (`5a4334a~1`): 3 `mco_abr1` cells differ in both melanin figures, labels of `ayg1`, `t4hn_reductase`, `tyrosinase` change (same as the relabel note).

Footnote text changed (heatmap): old "Blue steps with a dagger (mco_abr1, laccase_diphenol): the target holds nearly all candidates and the step stays blue by owner ruling. mco_abr1 is drawn without the 254 Fet3 dual-hit proteins (1,664 of 1,918 rows remain)." New "Dagger (laccase_diphenol only): the target holds all 402 of 402 candidate proteins, so the call is close to an HMM hit; the step stays blue by owner ruling. mco_abr1 has no dagger: it is drawn without the 254 Fet3 dual-hit proteins and the target holds 1,664 of 1,918 candidate proteins (86.8%)."

Files: `reports/melanin/figures/out/fig4_clade_step_heatmap_class.{png,svg,tsv,numbers.txt}`, `fig4b_clade_step_heatmap_class_treeorder.{png,svg,tsv,numbers.txt}`. The melanin REPORT.md does not embed fig4 or fig4b.

## 2. Figures 1, 2 and 3 of the report, redrawn

Script: `reports/melanin/figures/bin/fig_melanin.py` (changed). Command, run from `analysis/pathway_census`:
`/usr/bin/python3.12 reports/melanin/figures/bin/fig_melanin.py --tables reports/melanin/tables_relabel --out-dir reports/melanin/figures/out`
Same file names as before, so the image links in REPORT.md stay valid: `fig1_step_presence_by_class.{png,pdf}`, `fig2_four_class_by_clade.{png,pdf}`, `fig3_rule_sensitivity.{png,pdf}`. Old versions are in git (`HEAD~` of the commit that adds this note).

Changes:
- Figure 1: blue panels now hold the 7 placed DHN steps and the 3 placed L-DOPA steps. `t4hn_reductase`, `ayg1`, `tyrosinase`, `hppd`, `hmga` are in the grey panel ("family present, not a placed call"). `mco_abr1` has no Fet3 dual-hit proteins (1,647 genomes).
- Figure 2: redrawn from `tables_relabel` (headline `D_pks` / `L_route`; not asked for, but it is stale otherwise: the old figure shows 9,232 L-DOPA-only genomes style values).
- Figure 3: pair `D_pks | L_nontyr` is not drawn (it equals the headline pair now); the other five pairs come from `tables_relabel/sensitivity_four_class.tsv`.

### Figure 1 caption
Old: "*Percent of searched genomes with a placed call, by class (classes with 25 or more genomes; class size in brackets). Blue panels are placed steps. The grey panel is family present, not a placed step. This figure is evidence for where each step has placed calls, not for pathway presence: a blank cell is "no placed call", and the placement targets are bounded by the labelled leaves (section 4). Read the Dothideomycetes row with section 4.2: 2,550 genomes have a PKS hit row and 5 have a placed call. Classes with no label (177 genomes) are drawn as "(no label)". [PDF](figures/out/fig1_step_presence_by_class.pdf)*"

New: "*Percent of searched genomes (23,376; class size in brackets, classes with 25 or more genomes) with a placed call. Blue panels are the 7 placed DHN steps and the 3 placed L-DOPA steps. The grey panel holds the 5 family present steps (`t4hn_reductase`, `ayg1`, `tyrosinase`, `hppd`, `hmga`); its numbers are the share of genomes with a protein in the step's target region, and they are not placed calls. `mco_abr1` is drawn without the 254 proteins that also hit the Fet3 HMM (1,647 genomes, 7.0%). This figure is evidence for where each placed step has a call, not for pathway presence: a blank cell is "no placed call", and the placement targets are bounded by the labelled leaves (section 4). Read the Dothideomycetes row with section 4.2: 2,550 genomes have a PKS hit row and 5 have a placed call. Classes with no label (177 genomes) are drawn as "(no label)". [PDF](figures/out/fig1_step_presence_by_class.pdf)*"

### Figure 2 caption (only the last two sentences change)
Old: "... Read it with Figure 3: under the strict route rule the blue and green segments change, and under the wide rule they grow. ..."
New: "... Read it with Figure 3: under the strict route rule the blue segments shrink, and under the wide rule they grow. The green segment ("both") is empty under the headline rules (0 species and 0 genomes). ..." (MEASURED `tables_relabel/sensitivity_four_class.tsv`: both = 0 in the headline row.) The sentence "This figure is evidence that the four classes are lineage-structured under these rules; it does not show why." stays.

### Figure 3 caption
Old: "*Species level (any genome positive) and genome level for each rule pair. This figure is evidence that the split between the four classes depends on the rule, not that any rule is right. Read the wide rule (any placed step) and the headline against the strict route: the strict rule moves 1,036 species from "both" to "L-DOPA only" because it needs `t3hn_reductase`. The `D_pks / L_nontyr` pair shows how much of the L-DOPA column is the tyrosinase family: without it, "L-DOPA only" is 20 species and "both" is 0. [PDF](figures/out/fig3_rule_sensitivity.pdf)*"

New: "*Species level (any genome positive; 7,387 species) and genome level (23,376 searched genomes) for five rule pairs. The pair `D_pks / L_nontyr` is not drawn: it equals the headline pair now. This figure is evidence that the split between the four classes depends on the rule, not that any rule is right. Read the wide rule (any placed step) and the headline against the strict route: the strict rule moves DHN only from 1,858 to 703 species because it needs `scytalone_dehydratase` and `t3hn_reductase` placed. The L-DOPA side is 20 species (headline, strict, strict with oxidase) or 19 (wide), and "both" is 0 except under the wide rule (15). L-DOPA is positive in 250 genomes, and this rests on `laccase_diphenol` (215 genomes) and the two Asp-melanin steps (35 more); `tyrosinase` is family present and is not counted. The search-hit rows are a contrast (3,124 species "both") and not placed calls. [PDF](figures/out/fig3_rule_sensitivity.pdf)*"
Numbers: MEASURED, `tables_relabel/sensitivity_four_class.tsv` (read from the redrawn figure and the 2026-11-29 note values 1,858 / 20 / 0 / 5,509; 703 / 20 / 0 / 6,664; 28 / 20 / 0 / 7,339; wide 2,967 / 19 / 15 / 4,386; hit level 1,610 L-DOPA only, 3,124 both, 2,548 neither). UNVERIFIED: the sentence "250 = 215 + 35" repeats the 2026-11-29 note (Table 5 `L_dopa` 215 and `L_route` 250).

## 3. Section 6 (D_pks / L_route kept, owner decision)

Headline stays `D_pks` / `L_route`: species 1,858 / 20 / 0 / 5,509; genomes 5,523 / 250 / 0 / 17,603. Caveat to write next to the headline: L_route has 250 genomes and rests on `laccase_diphenol` (215 genomes) and the two Asp-melanin steps only; no tyrosinase.

`tables_relabel/` was not regenerated: the existing files are current (the rule code and inputs did not change in this session). The `tables/` folder of the report still holds the old tables.

Command for the main session (run from `analysis/pathway_census`; this edits REPORT.md in place):
```
M=$PWD/results
/usr/bin/python3.12 -B reports/melanin/bin/make_report_tables.py --report reports/melanin/REPORT.md --tables reports/melanin/tables_relabel \
  --pathways pathways --min-scores "$M/step3/melanin_myco/min_scores.combined.omt100.6.PROVISIONAL.tsv" \
  --search-summary "$M/search/melanin_myco_full/summary.txt" --summary-v1 "$M/step5/other_steps_summary.tsv" \
  --summary-v2 "$M/step5/other_steps_summary.v2.tsv" --summary-allplace "$M/step5/other_steps_summary.allplace.tsv" \
  --pks-calls "$M/step5/melanin_dhn/pks_joint_id0.8/joint_report/calls_per_step.tsv"
```
(`$M` is the results folder of this worktree, as in `reports/melanin/bin/run_tables.sh`; do not run `run_tables.sh` itself: it rebuilds `reports/melanin/tables`, not `tables_relabel`.)

I ran that command on a copy of REPORT.md in scratch (not on the real file). Expected diff, saved as `docs/superpowers/notes/2026-11-30-melanin-report-blocks.diff` (unified diff, 149 changed lines, from `diff -U0 REPORT.md regenerated`). Blocks that change: `phylum_steps` (mco_abr1 Ascomycota 1,897 (9.9) to 1,647 (8.6); all searched 1,897 (8.1) to 1,647 (7.0)), `collapse` (re-annotated genomes 5 to 6), `rules`, `sensitivity`, `four_phylum`, `four_class`, `four_order`, `dominant`, `reannot` (6 rows: F3547434 is added). Blocks `steps` and `placement` do not change (their labels, Table 2 rows and trap text are manual edits; see section 4 of the relabel note). The prose outside the blocks (Table 5 and 6 captions, headline paragraph, bullets, Table 8 caption "five", heading 6.4 "five") is manual; replacement text is in section 4 of the relabel note, with the correction in section 4 below.

## 4. n 23,371 (old report) against 23,370 (new table): resolved

Cause: the number of re-annotated genomes. MEASURED from the files:
- `reports/melanin/tables/primary_without_5_reannotated.tsv` (old): n 23,371, neither 8,616 (23,376 - 5).
- `reports/melanin/tables_mco_only/` and `tables_relabel/` (new): n 23,370 (23,376 - 6). `tables_mco_only` has neither 8,615, so the one genome is a "neither" genome.
- The extra genome is **F3547434**, *Arxiozyma pintolopesii* (class Saccharomycetes, alias prefix F201F649, GCA_059056125.1). It is the sixth row of `prefix_aliases.tsv`, added by commit `1c867bc` ("add sixth alias row F3547434 (Arxiozyma pintolopesii RIM), owner approved"). The old report tables were built with 5 alias rows. `reannotated_5_genomes.tsv` has 6 rows in `tables_mco_only/` and `tables_relabel/` (5 in `tables/`). It has no placed call and no hit row (`reannotated_5_hit_rows.tsv`, all 0), so it is "neither" under every rule.
- Species level is unchanged: n 7,385 in both (Arxiozyma pintolopesii has another genome).

Consequence for the report text: "the 5 re-annotated genomes" should read "the 6 re-annotated genomes" (6.4 heading, Table 8 caption "The five genomes", the section 6.5 bullet, the `collapse` block line, which regenerates to 6). The relabel note's bullet becomes: "**The 6 re-annotated genomes.** Dropping them changes the headline genome counts from 5,523 / 250 / 0 / 17,603 to 5,523 / 250 / 0 / 17,597 (n 23,370) and the species counts from 5,509 to 5,507 neither (n 7,385; ...)". The 2026-11-24 prefix note and carotenoid note speak of 5 genomes; they were written before the sixth row. UNVERIFIED: whether other reports (carotenoid, mycosporine) use the 5-row or the 6-row alias file.

## 5. Problems and unverified

- Dagger threshold undefined (section 1).
- REPORT.md was not changed; its Figure 1 to 3 links now point at the redrawn images, so the report text and captions disagree until the main session applies sections 2 to 4.
- Heatmap `check_relabel_cells.py` must be run from `reports/` (paths are relative to it).
- Gain/loss figures and all PENDING null results are untouched (`wt_gainloss_mm`).
