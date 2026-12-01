# Carotenoid heatmap: astaxanthin_synthase floor-300 column and ylo1 cutoff check

Date: 2026-11-28. PROVISIONAL. Branch `pathway-census-melanin-myco`. Nothing pushed, merged or published. MEASURED = computed by a script named here. UNVERIFIED = not checked. Cutoffs were not changed.

## 1. astaxanthin_synthase now uses the floor-300 run

Run used (read only): `wt_realdata/analysis/pathway_census/results/search/astaxanthin_floor300/` (min score 300 bits, basis "lower cutoff under test", rule value 1332.5; searched 23,376 genomes, the same set as `search/carotenoid_full`, MEASURED). Its candidate files are byte-identical to `wt_pigment/.../search/astaxanthin_floor300/` (cmp on chunk 3; sizes equal for all chunks). `search/astaxanthin_floor300_v2` in wt_pigment is a later re-search and was not used.
- Search hits: 4,459 candidates, 1,937 genomes (MEASURED; equals the report's numbers and `step5/pigment_replace/astaxanthin_synthase/SUMMARY.tsv`).
- Placement (`pigment_replace/astaxanthin_synthase/compare.json`, MEASURED): 4,459 placed; 0 in the target; labels decoy 4,288, outgroup 159, unassigned 12. The target holds only the 2 references, so no candidate is "assigned". The column stays grey with hatching (search hit only).
- Config: `reports/carotenoid/figures/bin/carotenoid_heatmap_steps.tsv` (astaxanthin_synthase caveat text). Builder `bin/build_pigment_copy_matrix.py` got an option `--search-dir PATHWAY_SET:STEP=dir` that sets the candidate folder of one hit-only step. Matrix rebuilt in `results/copy_matrix_carotenoid_heatmap/` (counts file: astaxanthin_synthase 4,459 rows, 1,937 genomes; other steps unchanged, MEASURED).
- Figure and table regenerated: `reports/carotenoid/figures/out/fig_clade_step_heatmap_class.{png,svg,tsv,numbers.txt}`. I viewed the PNG. The first run cut the footnote at the right edge. I split it into two lines and viewed it again; all lines fit.
- In the 27 shown classes: 1,932 genomes have a hit (of 22,976). Tremellomycetes 536 of 556 (96%), Agaricomycetes 1,392 of 1,844 (75%), Cystobasidiomycetes 3 of 29 (10%), Microbotryomycetes 1 of 318 (<1%); all other shown classes 0. (The 5 genomes not in shown classes: 1,937 minus 1,932.)
- Footnote text now in the figure: "astaxanthin_synthase: floor 300 bits, 4,459 hits in 1,937 of 23,376 genomes. The target holds only the 2 references, so these are search hits only."
- Reading trap: the grey 96% in Tremellomycetes is not a pathway call. The report (section 6f) says the hits are mostly basidiomycete P450s and that only the 12 Phaffia candidates lie near the references (patristic distance 0.087; the next group at 1.0 or more). The figure gives 12 Phaffia genomes no visible mark. Suggest adding to the footnote: "only 12 Phaffia candidates are near the references" (not added; owner choice).

### Check against the report method (MEASURED, `check_vs_report_presence.tsv`)
The report's own functions (`fig_presence_heatmap.py`) were run per class with the floor-300 hits for astaxanthin_synthase (new option `--astax-search-dir`). The report table itself shows the 12-hit version, so this check confirms the same method on the floor-300 files, not the report's printed cells. Result: astaxanthin_synthase 0 mismatches in 27 classes. Whole table: 351 cells; with the old-tree ggpp file 3 mismatches (all ggpp_synthase), with the report's ggpp file 6 (all ggpp_synthase). These are the known ggpp differences from the earlier note. No other column differs.

## 2. ylo1 cutoff and the high hit rate

### How the cutoff was set (report section 2, `step2/carotenoid/`)
- References: 2 (Q1K615 Neurospora crassa ylo-1; F6IBC7 Gibberella fujikuroi carD). Decoys: 5, all aldehyde dehydrogenases (yeast ALDH6, ALDH4, HFD1, UGA2; A. nidulans AldA). ylo1 is itself an aldehyde dehydrogenase, EC 1.2.1.82 (from `pathways/carotenoid.yaml`).
- Rule cutoff: 640.7 = lowest leave-one-out score (loo values 641.4 and 640.7; own-HMM scores 1135.0 and 1138.4). Highest decoy score: 358.7. Ratio 640.7 / 358.7 = 1.8, the smallest of the seven steps with a held-out value (report figure 1).
- Used cutoff: 480.5 = 640.7 x 0.75, an owner override ("exploratory25", "lowered"; report section 2). The report says the two references are nearly identical, so the held-out value says little about distant homologs.
- Report counts (section 2 table): 13,590 candidate rows, 12,848 genomes with a row, of 23,376 searched. Section 2 text: 11,194 rows meet the rule value; 2,396 more score 480.5 to 640.6, in 2,219 genomes. In the 1,000-genome side run at floor 20 bits, 20,276 proteins; a second group at 300 to 480 bits (970 proteins) lies below both cutoffs and was not examined.
- ylo1 has no placement (report sections 2 and 6f-2 lists it as not placed). I did not check that the hits are orthologs (UNVERIFIED).
- The report already says (section 6d): "`ylo1` is at 90% or more in nearly every order of Pezizomycotina. That pattern fits a widely shared protein family, not a pathway-specific step. These are search hits and are not placed." The heatmap footnote does not say this yet.

### Sensitivity of the percent to the cutoff (MEASURED, `ylo1_threshold_sensitivity.py`, table `reports/carotenoid/figures/out/ylo1_threshold_sensitivity.tsv`)
Percent of searched genomes with at least one ylo1 hit whose best score is at or above the threshold. Thresholds: 480.5 (used), 640.7 (rule), 720.75 (1.5 x 480.5), 961.05 (1.5 x 640.7). The 480.5 column equals the heatmap (12,848 genomes).

| Class (searched genomes) | >=480.5 | >=640.7 | >=720.75 | >=961.05 |
|---|---:|---:|---:|---:|
| Sordariomycetes (5,981) | 97.9 | 96.4 | 92.2 | 35.3 |
| Eurotiomycetes (3,201) | 99.2 | 55.7 | 0.1 | 0.0 |
| Dothideomycetes (2,724) | 98.1 | 87.3 | 0.4 | 0.1 |
| Lecanoromycetes (478) | 90.6 | 77.0 | 0.0 | 0.0 |
| Leotiomycetes (429) | 98.4 | 97.4 | 70.6 | 0.0 |
| Pezizomycetes (171) | 76.6 | 0.6 | 0.6 | 0.6 |
| Orbiliomycetes (67) | 100.0 | 0.0 | 0.0 | 0.0 |
| Dipodascomycetes (393) | 5.3 | 0.0 | 0.0 | 0.0 |
| Pichiomycetes (2,929) | 0.1 | 0.0 | 0.0 | 0.0 |
| Agaricomycetes (1,844) | 0.1 | 0.1 | 0.1 | 0.0 |

Other classes: 0 to 1.7 percent at 480.5 (Lipomycetes 1.7) and 0 at the higher thresholds, except as shown. All searched genomes: 12,848 (480.5), 10,772 (640.7), 5,840 (720.75), 2,113 (961.05) of 23,376.

Reading: the ~98% is real at the cutoff used, but it is not stable. At the rule value, Eurotiomycetes fall from 99% to 56%, Pezizomycetes from 77% to 0.6%, Orbiliomycetes from 100% to 0%. At 720.75 only Sordariomycetes (92%) and Leotiomycetes (71%) stay high. At 961 (near the own-reference scores of 1135 to 1138) Sordariomycetes are 35%. The Sordariomycetes result holds up best, which fits references from Neurospora and Fusarium (both Sordariomycetes). That is a reading of the numbers, not a test of orthology (UNVERIFIED). The drop in other classes at scores below 720 means that many hits there are probably other aldehyde dehydrogenases (decoy-like), also UNVERIFIED because no placement was run.

### Recommended footnote wording (recommendation only; figure not changed)
Short, for the figure: "ylo1 (grey): search hits at 480.5 bits (the rule value, 640.7, lowered by 25%; decoy maximum 358.7). The family is an aldehyde dehydrogenase family shared by most Pezizomycotina, so a hit is family present, not a pathway call. The percent depends on the cutoff: at 640.7 bits Eurotiomycetes fall from 99% to 56% and Pezizomycetes from 77% to 0.6%. No placement."
Caption sentence (matches report section 6d): "ylo1 is a widely shared family in Pezizomycotina; its grey percent is not evidence of the neurosporaxanthin step."

## Problems and unverified
- The astaxanthin check uses the report's method on floor-300 files. It is not a cell-by-cell comparison with a printed report table (the report prints the 12-hit version).
- ylo1: no placement, so ortholog status of hits is UNVERIFIED. Why 98% of Ascomycota hit at 480.5 is explained by cutoff and family breadth in the numbers above, but the cause (other ALDH members) is not tested.
- "1.5x the cutoff" was taken as 1.5 x 480.5 = 720.75; 961.05 (1.5 x 640.7) is also given.
- The 5 shown-class-excluded genomes with astaxanthin hits (1,937 minus 1,932) were not listed by class.
