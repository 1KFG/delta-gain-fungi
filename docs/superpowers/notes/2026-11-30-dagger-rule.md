# Dagger rule for the pigment heatmaps (owner decision 2026-11-30)

Status: PROVISIONAL. MEASURED unless marked UNVERIFIED. No REPORT.md file was edited.

## 1. Rule and definition

A blue step (label `target` or `single_ref`) has a dagger if its target holds at least 95% of the placed candidate proteins. The dagger measures the tree only (owner decision 2026-11-30, second ruling).

Share = candidate proteins whose tree call (`our_clade` in the step's `assign.tsv`) is `target` / candidate proteins that were placed (`our_clade` is not `unassigned`).
All counts are taken on the tree/assign table before any post-placement filter. One definition for every step in the three heatmaps. For `mco_abr1` the Fet3 filter removes 254 proteins from the call after placement; this filter is not applied to the share (record table, 1,918 candidates).
The share over all candidate rows is a second column. It gives the same dagger set.

The dagger column is generated. Script: `reports/pigment_heatmap/bin/dagger_rule.py` (writes `reports/pigment_heatmap/tables/dagger_rule.tsv` and the `dagger` column of the three step configs). The heatmap script reads the column. Grey steps (`family_present`, `hit_only`) have no dagger. The `single_ref` double dagger is separate.

## 2. Table (candidate = rows of the step's assigned table)

| set | step | label | source file | target in tree (numerator) | placed in tree (denominator) | share of placed | share of all candidates | dagger |
|---|---|---|---|---|---|---|---|---|
| carotenoid | `ggpp_synthase` | target | `step5/pigment_v2/ggpp_synthase/oldtree/assigned.PROVISIONAL.tsv` | 31,296 | 46,726 | 67.0% | 59.6% |  |
| carotenoid | `phytoene_synthase` | target | `step5/carotenoid/phytoene_synthase_v2/assigned.PROVISIONAL.tsv` | 10,815 | 10,863 | 99.6% | 99.6% | **yes** |
| carotenoid | `lycopene_cyclase` | target | `step5/carotenoid/lycopene_cyclase_v2/assigned.PROVISIONAL.tsv` | 9,492 | 9,530 | 99.6% | 99.6% | **yes** |
| carotenoid | `phytoene_desaturase` | target | `step5/carotenoid/phytoene_desaturase/assigned.PROVISIONAL.tsv` | 9,760 | 9,760 | 100.0% | 99.8% | **yes** |
| carotenoid | `cart` | target | `step5/carotenoid/cart/assigned.PROVISIONAL.tsv` | 5,303 | 5,303 | 100.0% | 95.8% | **yes** |
| carotenoid | `cars` | single_ref | `step5/carotenoid/cars_v2/assigned.PROVISIONAL.tsv` | 331 | 1,682 | 19.7% | 18.3% |  |
| carotenoid | `tsp3` | single_ref | `step5/carotenoid/tsp3_v2/assigned.PROVISIONAL.tsv` | 319 | 2,119 | 15.1% | 14.4% |  |
| carotenoid | `acaa` | single_ref | `step5/carotenoid/acaa/assigned.PROVISIONAL.tsv` | 495 | 2,169 | 22.8% | 21.0% |  |
| carotenoid | `tsp2` | single_ref | `step5/carotenoid/tsp2/assigned.PROVISIONAL.tsv` | 829 | 1,188 | 69.8% | 69.3% |  |
| carotenoid | `tdh` | single_ref | `step5/carotenoid/tdh_id80/assigned.PROVISIONAL.tsv` | 882 | 6,142 | 14.4% | 14.4% |  |
| mycosporine | `ddgs` | target | `step5/mycosporine/ddgs_allplace/assigned.PROVISIONAL.tsv` | 8,864 | 8,865 | 100.0% | 100.0% | **yes** |
| mycosporine | `omt` | single_ref | `step5/mycosporine/omt_v2/assigned.PROVISIONAL.tsv` | 11,730 | 14,433 | 81.3% | 81.2% |  |
| melanin | `thn_synthase` | target | `step5/melanin_dhn/pks_joint_id0.8/assigned.thn_synthase.PROVISIONAL.tsv` | 3,163 | 7,168 | 44.1% | 43.4% |  |
| melanin | `hexaketide_pks` | target | `step5/melanin_dhn/pks_joint_id0.8/assigned.hexaketide_pks.PROVISIONAL.tsv` | 609 | 8,447 | 7.2% | 7.1% |  |
| melanin | `heptaketide_pks` | target | `step5/melanin_dhn/pks_joint_id0.8/assigned.heptaketide_pks.PROVISIONAL.tsv` | 2,123 | 2,130 | 99.7% | 96.5% | **yes** |
| melanin | `t3hn_reductase` | target | `step5/melanin_dhn/t3hn_reductase/assigned.PROVISIONAL.tsv` | 2,236 | 2,236 | 100.0% | 99.8% | **yes** |
| melanin | `scytalone_dehydratase` | target | `step5/melanin_dhn/scytalone_dehydratase_v2_allplace/assigned.PROVISIONAL.tsv` | 8,050 | 8,583 | 93.8% | 93.6% |  |
| melanin | `laccase_abr2` | target | `step5/melanin_dhn/laccase_abr2/assigned.PROVISIONAL.tsv` | 3,809 | 9,631 | 39.5% | 39.5% |  |
| melanin | `mco_abr1` | target | `copy_matrix_relabel/mco_abr1_no_fet3dual.assigned.tsv.zst` | 1,918 | 1,918 | 100.0% | 100.0% | **yes** |
| melanin | `laccase_diphenol` | target | `step5/melanin_ldopa/laccase_diphenol_v2_allplace/assigned.PROVISIONAL.tsv` | 402 | 402 | 100.0% | 100.0% | **yes** |
| melanin | `aspulvinone_e_synthase` | target | `step5/melanin_ldopa/aspulvinone_e_synthase/assigned.PROVISIONAL.tsv` | 83 | 168 | 49.4% | 49.4% |  |
| melanin | `asp_melanin_tyrosinase` | target | `step5/melanin_ldopa/asp_melanin_tyrosinase/assigned.PROVISIONAL.tsv` | 42 | 2,471 | 1.7% | 1.7% |  |

Grey steps are not in the table: `ayg1`, `t4hn_reductase`, `tyrosinase`, `hppd`, `hmga`, `atp_grasp_ligase`, `ylo1`, `crtr`, `astaxanthin_synthase`.
Source files are relative to a `results/` folder: `step5b`, `realdata` and `pigment` worktrees were read (read only). `mco_abr1`: both counts come from the record table `step5/melanin_dhn/mco_abr1/assigned.PROVISIONAL.tsv` (1,918; before the Fet3 filter). The heatmap cells use the relabelled table (1,664 proteins).
Cross-check: numerators and placed counts equal `call_target` and `candidates - call_unassigned` of `results/step5/other_steps_summary*.tsv` for the melanin and mycosporine steps that have a row there (for example `t3hn_reductase` 2,236 of 2,236; `scytalone_dehydratase` 8,050 of 8,583). The carotenoid steps and PKS steps have no summary row; they come from `assign.tsv` only.

## 3. Steps with a dagger

- melanin: `heptaketide_pks`, `t3hn_reductase`, `mco_abr1`, `laccase_diphenol`
- mycosporine: `ddgs`
- carotenoid: `phytoene_synthase`, `lycopene_cyclase`, `phytoene_desaturase`, `cart`

No `single_ref` step reaches 95% (`omt` 81.3%, `tsp2` 69.8%, others below 25%), so no step has both marks.

## 4. What changed against the previous figures

- Melanin: `mco_abr1` has a dagger (1,918 of 1,918 on the tree; the 2026-11-30 addendum removed it using 1,664 of 1,918, which mixed in the Fet3 filter). `laccase_diphenol` keeps it. New: `heptaketide_pks` (99.7%) and `t3hn_reductase` (100%). The PKS steps are now computed (the addendum of 2026-11-30 had them UNVERIFIED).
- Mycosporine: `ddgs` keeps its dagger (before: hand-set from caveat text).
- Carotenoid: new daggers on 4 steps (before: none). `ggpp_synthase` has none (67.0% of placed candidates, old tree).
- Cell values, labels and counts did not change: `check_relabel_cells.py` against HEAD gave 0 count differences and 0 label changes in melanin, melanin tree, mycosporine and carotenoid; 405 melanin cells and 81 mycosporine cells match the report tables (0 mismatches).
- Heatmap script: the dagger legend line now wraps to the figure width (before it ran off the right edge at 95% text length in the melanin figure). The `caveat` text "target holds ..." no longer sets the dagger; it was emptied in the configs.

## 5. Replacement text

Legend (all three heatmaps, generated):
"† the target holds nearly all candidate proteins of the step (at least 95% of the placed candidates), so the call is close to an HMM hit."

Footnote, melanin heatmaps (2 lines; changed on 2026-11-30, second ruling):
"Dagger rule (owner 2026-11-30; reports/pigment_heatmap/tables/dagger_rule.tsv): a blue step has a dagger if the target holds at least 95% of its placed candidate proteins. The share is counted on the tree call, before any later filter. Dagger: heptaketide_pks (2,123 of 2,130; 99.7%), t3hn_reductase (2,236 of 2,236), mco_abr1 (1,918 of 1,918), laccase_diphenol (402 of 402). The step stays blue. For mco_abr1 the Fet3 filter removes 254 proteins from the call after placement; the cells show the 1,664 that remain."
"No dagger (below 95%): scytalone_dehydratase 93.8% (8,050 of 8,583), aspulvinone_e_synthase 49.4%, laccase_abr2 39.5%, thn_synthase 44.1%, hexaketide_pks 7.2%, asp_melanin_tyrosinase 1.7%."

Footnote, mycosporine heatmap:
"ddgs (†): the target holds 8,864 of 8,865 placed candidate proteins (99.99%; rule: at least 95%). omt (‡) has 11,730 of 14,433 (81.3%) and no dagger."

Footnote, carotenoid heatmap:
"Dagger rule (owner 2026-11-30; ...): a blue step has a dagger if the target holds at least 95% of its placed candidate proteins. Dagger: phytoene_synthase (10,815 of 10,863; 99.6%), lycopene_cyclase (9,492 of 9,530; 99.6%), phytoene_desaturase (9,760 of 9,760), cart (5,303 of 5,303). No dagger: ggpp_synthase 67.0% (old tree), tsp2 69.8%, acaa 22.8%, cars 19.7%, tsp3 15.1%, tdh 14.4%. The single-reference steps keep their own double dagger."

Caption sentence (melanin REPORT, replaces "daggers: mco_abr1, laccase_diphenol" wording, and the REPORT section 0 / trap 1 sentence "the target still holds nearly all candidates ... (dagger in the heatmap)"):
"A dagger marks a blue step whose target holds at least 95% of the step's placed candidate proteins: heptaketide_pks, t3hn_reductase, mco_abr1 and laccase_diphenol. The share is counted on the tree call before the Fet3 filter (mco_abr1: 1,918 of 1,918; the filter removes 254 proteins after placement). scytalone_dehydratase (93.8%) has none."
Same style for the carotenoid and mycosporine captions with their step lists (section 3).

## 6. Problems and unverified

- "Placed" = candidates with a clade call other than `unassigned`. With all candidate rows as denominator the dagger set is the same (lowest dagger share: `heptaketide_pks` 96.5%, `cart` 95.8%).
- `mco_abr1` is now a dagger step by the tree-only rule. The cells still show the 1,664 proteins left after the Fet3 filter.
- `cart` and `heptaketide_pks` are near the threshold on the all-candidates share (95.8%, 96.5%).
- The tracked carotenoid and mycosporine rows in `copy_matrix_steps.tsv` are older copies of the specific configs (labels differ); their dagger column is copied from the specific configs. No figure uses those rows.
- `phytoene_synthase` and `lycopene_cyclase` share 9,372 target proteins (two-domain proteins); their daggers are not independent.
- UNVERIFIED: carotenoid numbers were read from the `wt_realdata` and `wt_pigment` result files (read only); I did not check them against the carotenoid REPORT.md.
- The PKS numerators use the `id0.8` joint run; the `allplace` PKS variants were not used.
- The REPORT.md files were not edited; their dagger wording differs until the main session applies section 5.
