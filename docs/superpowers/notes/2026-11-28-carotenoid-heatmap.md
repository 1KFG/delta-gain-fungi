# Carotenoid clade-by-step heatmap (class rows)

Date: 2026-11-28. PROVISIONAL. Branch `pathway-census-melanin-myco`. Nothing pushed, merged, rendered or published. MEASURED = computed by a script named here. UNVERIFIED = not checked.

## Files
- Figure script (shared): `analysis/pathway_census/reports/melanin/figures/bin/fig_clade_step_heatmap.py`. Changes: label `single_ref` (blue, dots, header mark `‡`, legend line); grey legend text now "no placed call (family present or search hit only). The percent is defined in the notes below."; option `--note-below` (full-width lines under the legend); header band sized to the longest step name (at most 1.35 in, the old size); dot legend says "blue steps only".
- Run scripts: `reports/carotenoid/figures/bin/run_clade_step_heatmap.sh`; new `reports/melanin/figures/bin/run_clade_step_heatmap.sh` (makes fig4 and fig4b; adds a footnote for `hppd`, `hmga`); mycosporine script unchanged.
- Config: `reports/carotenoid/figures/bin/carotenoid_heatmap_steps.tsv`. Check script: `reports/carotenoid/figures/bin/check_vs_report_presence.py`.
- Output: `reports/carotenoid/figures/out/fig_clade_step_heatmap_class.{png,svg,tsv,numbers.txt}` and `check_vs_report_presence.tsv`.
- Matrix: `results/copy_matrix_carotenoid_heatmap/` (git add -f). It is a new folder; `results/copy_matrix/carotenoid_*` is not changed.
- Modules: all carotenoid steps were already in `pathway_modules.DRAFT.tsv`. Not edited.

## Matrix command (login node, about 1 min)
`/usr/bin/python3.12 bin/build_pigment_copy_matrix.py --config reports/carotenoid/figures/bin/carotenoid_heatmap_steps.tsv --root rd=<wt_realdata>/analysis/pathway_census/results --root pv=<wt_pigment>/analysis/pathway_census/results --search-dir carotenoid=<wt_realdata>/.../results/search/carotenoid_full --genomes <wt_step5b>/.../results/genomes.tsv.zst --prefix-aliases prefix_aliases.tsv --pathway-set carotenoid --out-dir results/copy_matrix_carotenoid_heatmap`

## Placement files used (read only)
- 9 steps: `wt_realdata/analysis/pathway_census/results/step5/carotenoid/<run>/assigned.PROVISIONAL.tsv` with runs `phytoene_synthase_v2`, `lycopene_cyclase_v2`, `phytoene_desaturase`, `cart`, `cars_v2`, `tsp3_v2`, `acaa`, `tsp2`, `tdh_id80`. These are the files of the report's figure 7 command. Genome counts per step equal the old `results/copy_matrix/carotenoid_matrix_counts.tsv` (MEASURED).
- `ggpp_synthase`: `wt_pigment/.../results/step5/pigment_v2/ggpp_synthase/oldtree/assigned.PROVISIONAL.tsv` (old tree, re-cut domains, epa-ng 0.999): 31,296 assigned rows, 21,958 genomes. The report's figure 7 file (`wt_realdata/.../ggpp_synthase/assigned.PROVISIONAL.tsv`) has 31,243 rows and 21,933 genomes. The old `results/copy_matrix` carotenoid matrix used the 21,933 file. So the figure's ggpp column does NOT match the report's current file, by design (owner request); the difference is 25 genomes.
- Floors: ggpp 150 bits and astaxanthin 300 bits are inside the placement files. The hit-only columns (`ylo1`, `crtr`, `astaxanthin_synthase`) use `search/carotenoid_full` (cutoffs of the report's figure 7), not the floor-300 astaxanthin run. Rows and genomes: ylo1 13,590 / 12,848; crtr 46,698 / 23,021; astaxanthin_synthase 12 / 12 (all searched genomes). The astaxanthin floor-300 run (4,459 candidates, 1,937 genomes per the report) is not drawn. Choose which you want (UNVERIFIED which the owner means by "keep floors 150 and 300").

## Check against the report (MEASURED, `check_vs_report_presence.tsv`)
Method: the report's own functions (`fig_presence_heatmap.py`) run on the report files, per class, 27 classes x 13 steps = 351 cells, genome count with a call.
- With the report's ggpp file: 6 mismatches, all `ggpp_synthase` (Agaricomycetes +4, Chytridiomycetes +3, Malasseziomycetes +4, Mucoromycetes +9, Pichiomycetes +3, Sordariomycetes +2). Cause: the old-tree file has more genomes (25 more in all).
- With the old-tree ggpp file in the report method: 3 mismatches, all `ggpp_synthase` (Dipodascomycetes +2, Saccharomycetes +3, Sordariomycetes +1; the figure is higher by 6 genomes). Cause: the six alias-prefix genomes (Sugiyamaella, Blastobotrys, Fusarium oxysporum, two Arxiozyma, S. cerevisiae); my matrix maps their protein prefix to the table locus tag, the report method drops them. All six have a ggpp call.
- The other 12 steps: 0 mismatches in 324 cells.
Note: the report's text in section 6d does not have a `presence_by_class` table file; I recomputed it with the report's code. The report's figure 7 itself was not read cell by cell (the PNG has no table).

## Numbers (MEASURED)
- 27 classes shown (25 or more searched genomes, class label): 22,976 of 23,376 searched genomes. Not shown: 43 groups with 400 genomes, "(no label)" 177. 987 genomes were not searched and are in no denominator.
- Genomes with a call inside shown classes: ggpp 21,728 (old tree); phytoene_synthase 9,893; lycopene_cyclase 9,184; phytoene_desaturase 9,366; cart 4,608; cars 272; tsp3 272; acaa 270; tsp2 255; tdh 273; hits: ylo1 12,779; crtr 22,765; astaxanthin_synthase 12.
- Single-reference steps: Mucoromycetes 99/99/99/93/100 percent (cars/acaa/tsp3/tsp2/tdh, as drawn); the only other class with a call is Eurotiomycetes, 1 genome per step.
- Mucoromycetes copy medians among genomes with the step: phytoene_synthase 2, lycopene_cyclase 1, phytoene_desaturase 1, tsp2 3, tdh 2, cars 1, acaa 1, tsp3 1.
- The grey `crtr` column is 95 to 100 percent in most classes; it is a family hit, not a pathway call.

## DRAFT caption
*Percent of searched genomes with a call for the carotenoid steps, by class (27 classes with 25 or more searched genomes, 22,976 of 23,376 genomes; 400 genomes in 43 smaller or unlabelled groups, 177 of them with no class label, are not shown). Rows follow phylum, subphylum and genome count. Blue: at least one protein in the target clade of the step's tree; dot area is the median copy number among genomes with the step. Blue with a double dagger (`cars`, `acaa`, `tsp3`, `tsp2`, `tdh`): the target is a clade bounded by a few labelled leaves of a single-reference step, not an ortholog set; `cars` and `tsp3` are one protein set. Grey with hatching: no placed call. `ggpp_synthase` is the share of genomes with a call in the target of the old tree (21,958 genomes), because the target is unstable under bootstrap on all trees tested; `ylo1`, `crtr` and `astaxanthin_synthase` are the share of genomes with a search hit at the cutoff (`crtr` is family present). **The figure is evidence that the three core steps are called in Pezizomycotina and some Basidiomycota classes and that the five single-reference steps are called almost only in Mucoromycetes.** It does not show that a genome makes a carotenoid or the trisporoid pheromone, that grey cells are placed calls, or absence of a gene: a blank cell is no call at the cutoffs used (PROVISIONAL; the single-reference floors are not validated). `carx` cannot be placed and is not shown. Row order is taxonomic, not a tree.*

## Melanin and mycosporine regenerated
Tables (`.tsv`) are byte-identical to the earlier ones (MEASURED with cmp: fig4, fig4b, mycosporine). Viewed PNGs: layout unchanged; changes are the grey legend line, the dot legend text, a melanin footnote for `hppd` and `hmga`, and a smaller header band for mycosporine. Melanin header band is unchanged (the longest name fits 1.35 in or more).

## Problems and unverified
- Grey `ylo1` hit percent is high (about 98 percent in many Ascomycota classes) because its cutoff is a low floor; check the cutoff before using the column.
- The ggpp column differs from the report's current file by design (see above).
- The `hppd`/`hmga` footnote text is my reading of the melanin report (target holds nearly all candidates); not owner-checked.
- Figure width: the notes below the figure are long single lines; check at the publishing width.
