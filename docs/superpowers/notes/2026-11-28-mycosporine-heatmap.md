# Mycosporine clade-by-step heatmap (class rows)

Date: 2026-11-28. PROVISIONAL. Branch `pathway-census-melanin-myco`. Nothing pushed, merged, rendered or published. MEASURED = computed by the script named. UNVERIFIED = not checked.

## Files
- Figure script (shared with melanin): `analysis/pathway_census/reports/melanin/figures/bin/fig_clade_step_heatmap.py`. Changes: option `--footnote` (repeatable legend line); the dagger legend line prints only if a step has a `target holds` caveat; legend block 2 moves below block 1 when the figure is narrow (it was off the canvas for 3 steps).
- Run script: `analysis/pathway_census/reports/mycosporine/figures/bin/run_clade_step_heatmap.sh`.
- Figure steps config: `.../mycosporine/figures/bin/mycosporine_heatmap_steps.tsv`. It copies `copy_matrix_steps.tsv` with two changes for this figure: `omt` label `family_present`, and `ddgs` caveat `target holds 8,864 of 8,865 candidates` (gives the dagger). `copy_matrix_steps.tsv` and `pathway_modules.DRAFT.tsv` are not edited. The modules file already holds the three steps (`ddgs`, `omt` in "core scaffold"; `atp_grasp_ligase` in "side-chain ligation"); the owner columns are untouched.
- Output: `analysis/pathway_census/reports/mycosporine/figures/out/fig_clade_step_heatmap_class.{png,svg,tsv,numbers.txt}`.

## Inputs
- Matrix: `results/copy_matrix/mycosporine_copy_matrix.PROVISIONAL.tsv.zst` and `mycosporine_hit_copies.PROVISIONAL.tsv.zst` (built 2026-11-28 from the step5b files `step5/mycosporine/ddgs_allplace/assigned.PROVISIONAL.tsv` and `step5/mycosporine/omt_v2/assigned.PROVISIONAL.tsv`, the files the mycosporine report uses; hit copies from the search rows).
- Rows: taxonomy rule T from `reports/pigment_heatmap/tables/tree_vs_taxonomy/class_order_compare.tsv`.
- `omt` percent: genomes with a call in the target of the old `omt_v2` placement (11,730 assigned rows). It is drawn grey and hatched. It is not a placed call.
- Copy matrix rerun: NOT done. The matrix uses the same files as the report, so the report and figure agree. The pigment v2 re-search and rebuild (worktree `DeltaGain_Fungi_wt_pigment`, commit bc588b9: re-search of changed genomes, rebuilt ddgs/omt_v2 trees) is not in this branch. Whether those results change calls is UNVERIFIED. To use them, change the `source` paths in `copy_matrix_steps.tsv`, rerun `bin/build_pigment_copy_matrix.py` (about 1 min on the login node), then rerun the run script.

## Numbers (MEASURED)
- 27 classes shown (25 or more searched genomes, class label present): 22,976 of 23,376 searched genomes. Not shown: 43 groups with 400 genomes, of which "(no label)" has 177. 987 genomes in the table were not searched and are in no denominator.
- Check against `reports/mycosporine/figures/out/presence_by_class.tsv`: 81 cells (27 classes x 3 steps) compared, genome count and number with a call; 0 mismatches. (ddgs_placed, omt_placed, atp_grasp_ligase_hit columns.)
- Genomes with a call inside shown classes: ddgs 8,704; omt (target of omt_v2) 10,395; atp_grasp_ligase hit 8,777. Report totals over all 23,376 searched genomes: 8,760; 10,446; 8,859.
- ddgs median copy among genomes with the step is 1 in all 14 classes with a call; maximum copy in one genome is 3 (Sordariomycetes). So all ddgs dots have the same size.
- No dot is drawn for grey steps (as in the melanin figure). Hit-copy medians for `atp_grasp_ligase` are in the TSV (`median_copy_with`, `max_copy`), not shown.

## DRAFT caption
*Percent of searched genomes with a call for the three mycosporine steps, by class (27 classes with 25 or more searched genomes, 22,976 of 23,376 genomes; 400 genomes in 43 smaller or unlabelled groups, 177 of them with no class label, are not shown). Rows follow phylum, subphylum and genome count. Blue (`ddgs`): at least one protein in the target of the placement tree; the dagger marks that the target holds 8,864 of 8,865 candidates, so the call is close to an HMM hit. Grey with hatching: `omt` is the share of genomes with a call in the target of the old single-reference `omt_v2` tree, which is unstable under bootstrap, so it is labelled family present; `atp_grasp_ligase` is the share of genomes with an HMM hit at the cutoff and has no placement. Dot area is the median copy number among genomes with the step (all 1 for `ddgs`). **The figure is evidence that `ddgs` calls and `omt` and `atp_grasp_ligase` hits cluster in Pezizomycotina classes and some Basidiomycota classes and are near zero in yeast and early-diverging classes.** It does not show that any genome makes mycosporines, that the `omt` or `atp_grasp_ligase` cells are placed calls, or absence of a gene: a blank cell is no call at the cutoffs used (cutoffs PROVISIONAL; `omt` cutoff is an owner override at the decoy floor). Row order is taxonomic, not a tree.*

## Problems and unverified
- The figure has a wide empty band above the step names because the header height is fixed for 15 steps. Cosmetic.
- Grey legend text says "percent is genomes with an HMM hit"; for `omt` the percent is a tree-target share. Two footnote lines in the legend state this. Owner may want one text.
- Hatched cells with percent below about 5 are readable but light.
- `mg_glucosyltransferase` and `glutamicol_formation` are not shown (not searched).
