# Melanin and mycosporine relabel (stability rule, owner rulings of 2026-11-29): figures, gain/loss, replacement text

Date: 2026-11-30. Status: PROVISIONAL. MEASURED unless marked UNVERIFIED. No REPORT.md file was edited. The replacement text below is for the owner to apply.

## 0. State of the work

| item | state |
|---|---|
| Three heatmaps redrawn (melanin taxonomy and tree order, mycosporine, carotenoid) | done; every cell checked (section 2) |
| `mco_abr1` without the 254 Fet3 dual-hit proteins (melanin placement) | done; 1,918 to 1,664 assigned rows; genomes 1,897 to 1,647; genus tips 84 to 66 |
| Section 6 rules recounted under the new labels | done; tables `reports/melanin/tables_relabel/` and `tables_mco_only/` |
| DHN gain/loss: calls, ASR, events, 10,000 permutations, summary | done (`wt_gainloss_mm`, `results/gainloss/melanin_dhn_v2/`, `melanin_dhn_v2_anypks/`) |
| DHN gain/loss: matched null (N = 2,000), stationary null, any-PKS matched null | done 2026-11-30 (jobs 32599067, 32599068, 32599069 COMPLETED, exit 0; 4 tasks x 500 replicates each; sim_counts files have 42,000 rows = 500 x 84 tests per task (any-PKS: 20,000 = 500 x 40); no errors in the logs). Summaries run. Pagel not run (owner decision 2026-11-30; jobs 32599070 and 32599071 cancelled). |
| L-DOPA gain/loss | no placed step can be modelled (section 1.3). Nothing to run. |
| Mycosporine gain/loss | unchanged; checked by regenerating the calls (identical). |

Summaries were run with `bin/summarise_null_models.R` and `bin/summarise_gainloss_set.py --null-dir` for both sets; the q column used is `q.stationary_match0.1.all_edges` of `summary_pairs.tsv` (BH over 84 tests; any-PKS run over 40).

## 1. Gain and loss

### 1.1 Method and inputs (same as `results/gainloss/melanin_dhn/RUN.md`)

Same tree (`results/gainloss/tree.noMicrosporidia.nwk`, 1,613 tips, 1,609 with data), roots Blastocladiomycota (primary) and Chytridiomycota, ARD and ER fitted, lower AIC kept, 0.8 rule, 10,000 permutations, prevalence-matched null (window 10%, stationary root), N = 2,000 as 4 tasks of 500. Scripts unchanged. New script: `bin/filter_assigned_by_record.py` (removes the record proteins from an assigned file). Steps modelled (7): thn_synthase, hexaketide_pks, heptaketide_pks, t3hn_reductase, scytalone_dehydratase, laccase_abr2, mco_abr1. Not modelled: t4hn_reductase, ayg1 (family present), tyrosinase (family present, was the only modelled L-DOPA pigment step).

The 254 Fet3 dual-hit proteins: the record file of the metals run (`DeltaGain_Fungi_wt_rm_place/.../calls_ros_metal/mco_abr1_fet3_dual_removed.tsv`, 254 rows; copy in `results/gainloss/melanin_dhn_v2/`). All 254 are in the melanin `mco_abr1` assigned file (254 of 254; 1,918 rows). Removing them leaves 1,664 assigned rows and 1,647 genomes with a call (1,897 before; 250 genomes had a call only through removed proteins). Among the 1,654 genus representatives: 84 present tips become 66 (18 become absent, none become NA; checked tip by tip against the old calls). The other six steps are identical to the old calls table (0 differing cells). The result equals the metals-run figure of 84 to 66 tips although the placement differs (melanin tree against `mco2_joint`). The 4 proteins shared by `laccase_abr2` and `mco_abr1` (3 genomes) are not among the 254, so section 4.3 is unchanged.
UNVERIFIED: that the owner means the same Fet3 set in the melanin run as in the metals run (the rule used there is "assigned and has any `ferroxidase_fet3` candidate row"; here the record file is applied as it is, with no new Fet3 search).

### 1.2 Per-step counts (ARD, primary root Blastocladiomycota; `summary_steps.tsv`)

| Step | Present tips | Gains | Losses | Uncertain | Old (gains, losses, uncertain) |
|---|---:|---:|---:|---:|---|
| `thn_synthase` | 348 | 6 | 36 | 25 | 6, 36, 25 |
| `hexaketide_pks` | 85 | 0 | 43 | 143 | 0, 43, 143 |
| `heptaketide_pks` | 9 | 2 | 0 | 3 | 2, 0, 3 |
| `t3hn_reductase` | 141 | 0 | 18 | 19 | 0, 18, 19 |
| `scytalone_dehydratase` | 568 | 16 | 44 | 30 | 16, 44, 30 |
| `laccase_abr2` | 98 | 7 | 39 | 458 | 7, 39, 458 |
| `mco_abr1` (without the 254) | 66 | 1 | 45 | 106 | 1, 44, 116 (84 present tips) |
| `any_dhn_pks` (union run) | 402 | 7 | 41 | 24 | not re-asked; same union members |

Only `mco_abr1` changes. Its new counts equal those of the metals report (1, 45, 106). Genomes with data per step are in `calls.summary.tsv` (1,654 representatives, 4 NA): thn_synthase 348, hexaketide_pks 86, heptaketide_pks 10, t3hn_reductase 141, scytalone_dehydratase 572, laccase_abr2 98, mco_abr1 66 present. (The 1,609-tip counts in the table drop 11 tips that are not in the tree and the Microsporidia.)

### 1.3 L-DOPA

Present tips among the 1,650 representatives with data: `laccase_diphenol` 1, `asp_melanin_tyrosinase` 0, `aspulvinone_e_synthase` 0 (unchanged from `results/gainloss/melanin_ldopa/calls_all_steps.summary.tsv`). The 5-tip rule excludes all three. `tyrosinase` is family present and `hmga` was already family present. So no L-DOPA step is modelled. The old L-DOPA run (`results/gainloss/melanin_ldopa/`, tyrosinase 14 gains, 47 losses, 68 uncertain) stays in the folder as a record of a family-present step; it should not be interpreted as a placed-step result.

### 1.4 Co-events

**Tree-blind permutation test (MEASURED; 10,000 permutations; BH q over 84 tests now, 144 before).**
- All 5 pairs that passed the matched null before involve `t4hn_reductase` (co-loss with thn_synthase 17 against 3.10, ayg1 20 against 6.01, laccase_abr2 9 against 1.26, mco_abr1 17 against 2.72; co-gain with scytalone_dehydratase 4 against 0.11; q 0.036 to 0.043 at the p floor). All 5 vanish because `t4hn_reductase` is not modelled. The pair thn_synthase and ayg1 (co-loss 15, permutation q 0.001) and every other `ayg1` pair vanish for the same reason.
- Pairs that remain in the new run with permutation q below 0.05: thn_synthase and t3hn_reductase co-loss (4 observed, q 0.0026), thn_synthase and scytalone_dehydratase co-loss (13, q 0.0026), hexaketide_pks and scytalone_dehydratase co-loss (7, q 0.0051), scytalone_dehydratase and mco_abr1 co-gain (1, q 0.047). These four were at permutation q 0.001, 0.001, 0.001 and 0.023 in the old run. None of them passed the old matched null (old matched-null q of these pairs: see `results/gainloss/melanin_dhn/summary_pairs.tsv`, column `q.stationary_match0.1.all_edges`).
- New at permutation q just above 0.05: hexaketide_pks and mco_abr1 co-loss (8 observed, 7 before; q 0.052, was 0.074) and laccase_abr2 and mco_abr1 co-loss (5 observed, 3 before; q 0.052, was 0.168). These two counts rise because the `mco_abr1` events changed (45 losses, 106 uncertain).
- Any-PKS run (permutation, 40 tests now, 84 before): co-loss of `any_dhn_pks` with t3hn_reductase 4 (q 0.030), scytalone_dehydratase 15 (q 0.0032), laccase_abr2 6 (q 0.0032), mco_abr1 6 (q 0.010). Before, `any_dhn_pks` with `t4hn_reductase` (21 against 3.85, matched q 0.014) and `ayg1` (17 against 3.24, matched q 0.025) were the two matched-null results; both vanish. Matched null of the any-PKS run (N = 2,000, 40 tests): 0 of 40 have q below 0.05 (smallest q 0.107: scytalone_dehydratase with `any_dhn_pks` co-loss 15 against null mean 2.92, co-gain 2 against 0.11, and laccase_abr2 with `any_dhn_pks` co-loss 6 against 0.59; q 0.107 each). `any_dhn_pks` with t3hn_reductase 4 against 1.25 (q 0.632), with mco_abr1 6 against 0.99 (q 0.284). Before: 6 of 84 tests at q 0.014 to 0.028 (5 with t4hn_reductase, 1 with ayg1 and `any_dhn_pks`... see the old `summary_pairs.tsv`: ayg1 with t4hn_reductase 0.028, ayg1 with any_dhn_pks 0.025, t4hn_reductase with scytalone_dehydratase co-gain 0.014, with laccase_abr2 0.021, with mco_abr1 0.014, with any_dhn_pks 0.014).

**Matched null (N = 2,000; MEASURED; `summary_pairs.tsv`, column `q.stationary_match0.1.all_edges`, BH over 84 tests).** 0 of 84 tests have q below 0.05 (smallest q 0.866; internal edges: 0 of 84). Before: 5 of 144 tests. Pairs of the permutation list and of the changed `mco_abr1` events (observed co-loss branches, null mean, p, q):
- thn_synthase with t3hn_reductase: 4, 1.40, p 0.156, q 1.000.
- thn_synthase with scytalone_dehydratase: 13, 2.52, p 0.017, q 0.866.
- hexaketide_pks with scytalone_dehydratase: 7, 2.03, p 0.032, q 0.866.
- hexaketide_pks with mco_abr1: 8, 1.91, p 0.0515, q 0.866. **Not significant.**
- laccase_abr2 with mco_abr1: 5, 0.92, p 0.054, q 0.866. **Not significant.**
- scytalone_dehydratase with mco_abr1 co-gain: 1, 0.03, p 0.031, q 0.233.
Four of these have a raw p below 0.05 or near it, but none survives the BH correction over 84 tests. The tree-blind permutation q of these pairs (0.0025 to 0.052) does not carry over to the matched null.
As-specified (unmatched) stationary null, N = 2,000: 11 of 84 tests have q below 0.05 (all co-loss; observed 1 to 13 branches against null means of 0.0 to 0.09; for example thn_synthase with scytalone_dehydratase 13 against 0.091, hexaketide_pks with mco_abr1 8 against 0.000, laccase_abr2 with mco_abr1 5 against 0.005). This null does not match prevalence, so its null means are close to 0 for rare steps. It is shown only because the earlier run reported it too; the matched null is the headline.

**BUSCO note (`2026-11-29-t4hn-busco-check.md` in `wt_notes`).** That check reported co-loss of `t4hn_reductase` with thn_synthase, ayg1, laccase_abr2 and mco_abr1 and tested a completeness filter. `t4hn_reductase` has no row any more, so that result is not a result of the placed-step set. The check stays valid as a record about the family-present step. In the new run, none of the pairs tested there remains. The BUSCO filter was not run on the new calls (not done here).

### 1.5 Files

`wt_gainloss_mm`, `analysis/pathway_census/results/gainloss/`: `melanin_dhn_v2/` (calls, events, `summary_*.tsv`, `mco_abr1_no_fet3dual.assigned.tsv.zst`, record file, `steps.config.tsv`, `RUN.md`), `melanin_dhn_v2_anypks/`, `melanin_dhn_v2_null/`, `melanin_dhn_v2_anypks_null/`, `mycosporine_relabel_check/RUN.md`.

## 2. Heatmaps

Matrix: `results/copy_matrix_relabel/melanin_copy_matrix.PROVISIONAL.tsv.zst` (new; `mco_abr1` from the filtered file). Configs: `reports/pigment_heatmap/copy_matrix_steps.tsv` (melanin), `reports/mycosporine/figures/bin/mycosporine_heatmap_steps.tsv`, `reports/carotenoid/figures/bin/carotenoid_heatmap_steps.tsv`. The module draft `pathway_modules.DRAFT.tsv` is not edited. The script `fig_clade_step_heatmap.py` now wraps footnote lines to the figure width and sizes the legend from the line count.

| figure | change |
|---|---|
| melanin (taxonomy order and tree order) | `t4hn_reductase`, `ayg1`, `tyrosinase` grey with hatching; the footnote gives the reason (t4hn_reductase: target exists in 48 of 100 bootstrap trees; ayg1 267 of 283 leaves = 94.4%; tyrosinase 1,007 of 1,010 = 99.7%; rule at most 90%). hppd and hmga stay grey (662 of 667 and 75 of 76 leaves). PKS steps, t3hn_reductase, scytalone_dehydratase, laccase_abr2, mco_abr1, laccase_diphenol, aspulvinone_e_synthase, asp_melanin_tyrosinase blue. **Dagger kept on `mco_abr1` and `laccase_diphenol`** (both stay blue and the target holds nearly all candidates; ayg1 and tyrosinase lose the dagger because they are grey). `laccase_abr2`: footnote, target exists in 100 of 100 bootstrap trees, median Jaccard 0.317 (flag below 0.5). PKS footnote: 88, 99, 81 of 100. `mco_abr1` is drawn without the 254 (3 class cells change: Eurotiomycetes 1,638 to 1,463 genomes, Lecanoromycetes 207 to 133, one no-label genome 1 to 0; Sordariomycetes and Dothideomycetes cells are unchanged). |
| mycosporine | `omt` blue with the dagger-type mark ‡ (single-reference placement) and the old omt_v2 percent (10,446 genomes). Footnote: leaf-set flag on the rebuilt 50-leaf tree (median Jaccard 0.09; old tree 0.93). `ddgs` keeps its dagger. |
| carotenoid | `ggpp_synthase` blue, percent from the old tree (21,958 genomes). Footnote replaced: target stable by the rule (exists in 100 of 100 bootstrap trees; median Jaccard 0.70 on the old tree); the leaf-set flag applies to the rebuilt tree (median Jaccard 0.47 on that tree, from `2026-11-28-pigment-larger-trees.md` of `wt_pigment`). `phytoene_synthase` blue with the exception footnote: target exists in 74 of 100 bootstrap trees, below the 80% line, kept by owner exception. Footnotes for the PS and LC pair (9,372 shared target proteins; exclusivity 0.132 and 0.013; domains disjoint in 9,368 of 9,372) and for `cars` and `tsp3` (319 shared; exclusivity 0.036 and 0.000). |

Cell checks (`reports/melanin/figures/bin/check_relabel_cells.py`, output `figures/out/check_relabel_cells.txt`): melanin 1,050 cells (both orders) differ from the earlier table only in `mco_abr1` (3 cells); mycosporine 210 and carotenoid 910 cells have no count difference from the earlier tables, only labels change. 405 shown melanin cells equal the report-method table `tables_mco_only/step_presence_by_class.tsv` (0 mismatches); 81 shown mycosporine cells equal `presence_by_class.tsv` (0 mismatches). The carotenoid ggpp column uses the re-cut old-tree file (21,958 genomes); the report's figure 7 uses the earlier file (21,933 genomes). This difference of 25 genomes is by owner request and was known before (note 2026-11-28-carotenoid-heatmap.md). I did not recompute the carotenoid report-method check in this session (the matrix and the config counts did not change).

## 3. Section 6 under the new labels (tables)

Under the new labels only placed steps count. `reports/melanin/bin/relabel_rules.py` recomputes the rule columns from placed steps (7 DHN steps; `laccase_diphenol`, `aspulvinone_e_synthase`, `asp_melanin_tyrosinase` for L-DOPA). The rules are PROPOSED. `L_route` has no tyrosinase now, so it equals `L_nontyr` (250 genomes). Which rule is the headline is an owner decision. Two table sets exist:
- `reports/melanin/tables_mco_only/`: old rules (tyrosinase, ayg1 and t4hn counted as placed), only `mco_abr1` changed. Use this to see the effect of the Fet3 ruling alone.
- `reports/melanin/tables_relabel/`: new rules.

Effect of the Fet3 ruling alone (genome counts): `D_any` 10,992 to 10,991; `D_pks`, `D_route`, `D_route_ox`, `L_*` unchanged; headline `D_pks`/`L_route` unchanged (316, 9,232, 5,207, 8,621). Wide rule `D_any`/`L_any`: 426, 3,883, 10,566, 8,501 to 426, 3,884, 10,565, 8,501.

## 4. Replacement text

Each block gives the old text and the new text. Numbers were taken from the files named. Where a number is PENDING it comes from the null jobs.

### 4.1 Melanin top callout (`## What this is, and where it stops being reliable`)

Old (bullet 2): "A `target` call means that a protein sits in a tree region bounded by the labelled leaves put in that step's tree (references, decoys, named members, outgroups). The call depends on which leaves were chosen. It is not an ortholog call. For `ayg1`, `mco_abr1`, `hmga`, `laccase_diphenol`, `tyrosinase` and `hppd` the target holds almost every candidate, so the call carries little or no information beyond "the HMM hit"."

New: "A `target` call means that a protein sits in a tree region bounded by the labelled leaves put in that step's tree (references, decoys, named members, outgroups). The call depends on which leaves were chosen. It is not an ortholog call. A step is labelled `target` only if three terms hold (owner rule of 2026-11-28, applied 2026-11-29): the target holds at most 90% of the tree leaves, the target region exists in at least 80% of the bootstrap trees, and at least 50% of the step's proteins are not in the target of another step. Five steps are labelled **family present** and are not placed calls: `t4hn_reductase` (target region in 48 of 100 bootstrap trees), `ayg1` (target holds 267 of 283 leaves, 94.4%), `tyrosinase` (1,007 of 1,010 leaves, 99.7%), `hppd` (662 of 667) and `hmga` (75 of 76). For `mco_abr1` and `laccase_diphenol` the target holds nearly all candidates and the step stays `target` by owner ruling (dagger in the heatmap). `laccase_abr2` is `target` with a leaf-set flag: the region exists in 100 of 100 bootstrap trees, but the median Jaccard of its leaf set with the target is 0.317 (flag below 0.5)."

Old (bullet 3): "The tyrosinase and hppd trees have only 3 and 4 labelled leaves outside the target. "Tyrosinase placed" and "hppd placed" read as "family present"."
New: "The tyrosinase and hppd trees have only 3 and 4 labelled leaves outside the target. Both are labelled family present."

Old (bullet 4): "The PKS steps share one joint tree at identity 0.8. ... There is no outgroup in the PKS tree." Keep. Add at the end: "The target region of `thn_synthase`, `hexaketide_pks` and `heptaketide_pks` exists in 88, 99 and 81 of 100 NNI bootstrap trees (full-length tree)."

Old (bullet 5): "The per-species comparison (section 6) uses placed-step calls only. Its presence rules are PROPOSED. A different reasonable rule moves the counts by thousands of species (section 6.3). The comparison reports counts only."
New: "The per-species comparison (section 6) uses placed-step calls only. `t4hn_reductase`, `ayg1` and `tyrosinase` are no longer placed steps, so the rules and counts of section 6 changed (section 6.2). The L-DOPA side has no tyrosinase left: 250 genomes are positive (`laccase_diphenol` 215 genomes and 35 more with both Asp-melanin steps). A different reasonable rule moves the counts by thousands of species. The comparison reports counts only."

Old (bullet 6): "Gain and loss (section 7) cover the placed steps only. Co-loss of `t4hn_reductase` with four other DHN steps exceeds the matched null, with q floor 0.036 at N = 2,000. Model choice (ARD against ER) changes gain counts strongly."
New: "Gain and loss (section 7) cover 7 placed DHN steps. `t4hn_reductase` and `ayg1` are family present and are not modelled, so the co-loss results that involved `t4hn_reductase` (5 of 144 tests at q below 0.05 before) no longer exist. Matched-null result of the 7-step run: 0 of 84 tests with q below 0.05 (smallest q 0.866). `mco_abr1` is counted without the 254 proteins that also hit the Fet3 HMM (owner ruling 2026-11-29). Model choice (ARD against ER) changes gain counts strongly."

### 4.2 Melanin section 1

Old 1: "**The search covers every genome with proteins.** 18 HMMs (15 are melanin steps) ran on 244,451,875 proteins in 23,376 genomes with no missing or duplicate genome. Of the 15 melanin steps, 12 are placed on a tree, 3 are PKS steps placed on one joint tree, and none is left as a search-hit step (section 3)."
New 1: "... Of the 15 melanin steps, 12 are placed on a tree and 3 are PKS steps placed on one joint tree, and none is left as a search-hit step (section 3). By the stability rule 10 of the 15 are `target` and 5 are `family present` (`t4hn_reductase`, `ayg1`, `tyrosinase`, `hppd`, `hmga`; section 4.1)."
(12 + 3 = 15 as before: the old sentence read "12 are placed, 3 are PKS"; keep as the file states and add the label sentence. 10 target = 3 PKS + t3hn, scytalone, laccase_abr2, mco_abr1, laccase_diphenol, aspulvinone_e_synthase, asp_melanin_tyrosinase.)

Old 2: "**Step presence differs by clade.** Placed `tyrosinase` calls are in 14,219 of 23,376 genomes (60.8 %), `thn_synthase` in 3,124 (13.4 %), `heptaketide_pks` in 2,091 (8.9 %), `hexaketide_pks` in 600 (2.6 %). Placed PKS calls are almost all in Ascomycota; placed tyrosinase calls are in Ascomycota (12,643 of 19,203) and Basidiomycota (1,491 of 3,242) (section 5)."
New 2: "**Step presence differs by clade.** `thn_synthase` is placed in 3,124 of 23,376 genomes (13.4 %), `heptaketide_pks` in 2,091 (8.9 %), `hexaketide_pks` in 600 (2.6 %). A protein in the `tyrosinase` target region (family present, not a placed call) is in 14,219 genomes (60.8 %): Ascomycota 12,643 of 19,203 and Basidiomycota 1,491 of 3,242. Placed PKS calls are almost all in Ascomycota (section 5)." (All numbers from `tables_mco_only/step_presence_by_phylum.tsv` and Table 3; the PKS and tyrosinase counts are unchanged by the relabel.)

Old 3: "**The headline per-species comparison.** Under the PROPOSED headline rules (`D_pks`, `L_route`), of 7,387 species: DHN only 133, L-DOPA only 2,933, both 1,725, neither 2,596. At genome level (23,376): 316, 9,232, 5,207, 8,621 (section 6)."
New 3: "**The per-species comparison.** Under the placed-step rules (`D_pks`, `L_route`), of 7,387 species: DHN only 1,858, L-DOPA only 20, both 0, neither 5,509. At genome level (23,376): 5,523, 250, 0, 17,603 (section 6). The earlier headline (133, 2,933, 1,725, 2,596 species; 316, 9,232, 5,207, 8,621 genomes) counted the `tyrosinase` family as a placed L-DOPA step. With the tyrosinase-family hit counted as family-level evidence, the counts are unchanged by the Fet3 ruling (`tables_mco_only/sensitivity_four_class.tsv`)."

Old 4: "**The result depends on the rule.** The strict yaml-route rule gives DHN only 2, L-DOPA only 3,969, both 689, neither 2,727 species. The wide rule (any placed step) gives 162, 1,714, 2,949, 2,562. The strict rule is small because no genome has all placed steps of the hexaketide or heptaketide route: 1,214 genomes have `heptaketide_pks`, `ayg1`, `t4hn_reductase` and `scytalone_dehydratase` placed and none of them has a placed `t3hn_reductase` (section 6.3)."
New 4: "**The result depends on the rule.** The strict yaml-route rule (placed steps only: the PKS step, `scytalone_dehydratase`, `t3hn_reductase`) gives DHN only 703, L-DOPA only 20, both 0, neither 6,664 species. The wide rule (any placed step) gives 2,967, 19, 15, 4,386. The strict rule is small outside route (a) because almost no genome has all placed steps of the hexaketide or heptaketide route: 1,219 genomes have `heptaketide_pks` and `scytalone_dehydratase` placed and none has a placed `t3hn_reductase`; for the hexaketide route 559 genomes and 1 (section 6.3)."

Old 5: "**The L-DOPA side is dominated by the tyrosinase family.** `L_route` is positive in 14,439 genomes, of which 14,219 have placed `tyrosinase`. Without the tyrosinase family only 250 genomes are positive (`laccase_diphenol` 215 genomes, and 35 more genomes with both Asp-melanin steps; section 6.3)."
New 5: "**The L-DOPA side has no tyrosinase left.** `tyrosinase` is family present (1,007 of 1,010 tree leaves in the target), so `L_route` counts only `laccase_diphenol` (215 genomes) and genomes with both Asp-melanin steps (35 more): 250 genomes (section 6.3). With the tyrosinase family counted, 14,439 genomes were positive."

Item 6 (heptaketide) unchanged.

### 4.3 Melanin section 4

Table 2, rows (new values). `ayg1`, `t4hn_reductase` and `tyrosinase` rows keep their counts; add the label in the "Run used" cell: "(family present)". The `mco_abr1` row: old "`mco_abr1` | `mco_abr1` | 1,918 | 1,918 | 0 | 0 | 1,897 | 23,376". New: "`mco_abr1` | `mco_abr1`, without the 254 Fet3 dual-hit proteins | 1,918 | 1,664 | 0 | 0 | 1,647 | 23,376" (the 254 are listed in `results/gainloss/melanin_dhn_v2/mco_abr1_fet3_dual_removed.tsv`; they stay in "Candidate proteins"; the Target column counts what remains; 254 rows are removed by the Fet3 rule and are not on the other side of the tree).
Add under Table 2: "Table 2 labels. `target`: `thn_synthase`, `hexaketide_pks`, `heptaketide_pks`, `t3hn_reductase`, `scytalone_dehydratase`, `laccase_abr2` (leaf-set flag), `mco_abr1`, `laccase_diphenol`, `aspulvinone_e_synthase`, `asp_melanin_tyrosinase`. `family present`: `t4hn_reductase`, `ayg1`, `tyrosinase`, `hppd`, `hmga`. Source of the three terms: `term_b_table.tsv` (`wt_bootstrap`) and the exclusivity note of 2026-11-29 (`wt_notes`)."

Old trap 1: "**A large target is not a result.** `tyrosinase`: target 1,007 of 1,010 leaves (3 vertebrate outgroups outside); 50,447 of the 50,452 candidate rows are target (5 rows were not placed). `hppd_v2`: target 662 of 667 leaves. `ayg1` 11,835 of 11,835, `mco_abr1` 1,918 of 1,918, `hmga` 2,313 of 2,313 (one archaeal outgroup). In these steps the target says "near the references in a tree with few neighbours"."
New trap 1: "**A large target is not a result.** `tyrosinase`: target 1,007 of 1,010 leaves (99.7%; 3 vertebrate outgroups outside); 50,447 of the 50,452 candidate rows are target (5 rows were not placed). `hppd_v2`: 662 of 667 leaves (99.3%). `ayg1`: 267 of 283 leaves (94.4%) and 11,835 of 11,836 candidates. `hmga`: 75 of 76 leaves (98.7%; one archaeal outgroup). These five are labelled family present (term (a): at most 90% of the leaves). `mco_abr1` (106 of 124 leaves, 85.5%; 1,918 of 1,918 candidates in the target) and `laccase_diphenol` (70 of 87 leaves, 80.5%; 402 of 402) pass term (a) and stay `target`; in these two the target still holds nearly all candidates, so the call is close to an HMM hit (dagger in the heatmap). For `mco_abr1` 254 of the 1,918 proteins also hit the Fet3 HMM and are removed (owner ruling 2026-11-29): 1,664 remain."
(Leaf fractions from `term_b_table.tsv`: mco_abr1 106/124, laccase_diphenol 70/87, ayg1 267/283, tyrosinase 1007/1010; hppd and hmga from the exclusivity note.)

Add a new trap: "**`t4hn_reductase` is family present although 8,457 of 10,010 candidates are target.** The target region (192 of 281 leaves) exists in 48 of 100 bootstrap trees (the rule needs 80). Its median Jaccard with the target is 0.946 where the region exists and 0.0 if a tree without the region counts as 0. The step is not modelled in section 7."
Add: "**`laccase_abr2` carries a leaf-set flag.** The target region (82 of 267 leaves) exists in 100 of 100 bootstrap trees, but only 29 of them have exactly the same leaf set, and the median Jaccard is 0.317. The target label is kept (owner ruling). Read its counts as 'a region near the references', not as a fixed set of leaves."
Add under 4.2 after the support sentence: "The target region exists in 88, 99 and 81 of 100 NNI bootstrap trees for `thn_synthase`, `hexaketide_pks` and `heptaketide_pks`. For `heptaketide_pks` this is 1 tree above the 80 line."
Add under 4.3 (new bullet): "`mco_abr1` and `laccase_abr2` still share the same 4 proteins in 3 genomes. None of the 254 removed proteins is among them (checked)."

### 4.4 Melanin section 6

6.2, first paragraph. Old: "Rules are built from placed-step calls only. No step in either pathway is a search-hit-only step (`atp_grasp_ligase` is mycosporine). `hppd` and `hmga` are family present and are not counted. The PKS steps count by reaction, with the "any DHN PKS" column. A search-hit level rule is shown once, as a contrast, and is not a placed call."
New: "Rules are built from placed-step calls only. Placed steps are the 7 DHN steps `thn_synthase`, `hexaketide_pks`, `heptaketide_pks`, `t3hn_reductase`, `scytalone_dehydratase`, `laccase_abr2`, `mco_abr1` and the 3 L-DOPA steps `laccase_diphenol`, `aspulvinone_e_synthase`, `asp_melanin_tyrosinase`. `t4hn_reductase`, `ayg1`, `tyrosinase`, `hppd` and `hmga` are family present and are not counted. The yaml routes are applied without the family-present steps. The PKS steps count by reaction, with the "any DHN PKS" column. A search-hit level rule is shown once, as a contrast, and is not a placed call. `mco_abr1` is counted without the 254 Fet3 dual-hit proteins."

Table 5 (new, from `tables_relabel/rule_counts.tsv`):
| `D_any` | any placed call in any of the 7 placed DHN steps | 10,161 of 23,376 (43.5 %) |
| `D_pks` | (unchanged) | 5,523 of 23,376 (23.6 %) |
| `D_route` | all placed steps of at least one yaml PKS route (strict; `t4hn_reductase` and `ayg1` not required) | 1,968 of 23,376 (8.4 %) |
| `D_route_ox` | D_route and a placed laccase_abr2 or mco_abr1 | 82 of 23,376 (0.4 %) |
| `D_hit_any` | (unchanged) | 11,254 of 23,376 (48.1 %) |
| `L_any` | any placed call in laccase_diphenol, aspulvinone_e_synthase or asp_melanin_tyrosinase | 271 of 23,376 (1.2 %) |
| `L_dopa` | laccase_diphenol placed | 215 of 23,376 (0.9 %) |
| `L_tyr` | tyrosinase family present (target region hit; contrast only, not placed) | 14,219 of 23,376 (60.8 %) |
| `L_nontyr` | laccase_diphenol placed, or both Asp-melanin steps placed | 250 of 23,376 (1.1 %) |
| `L_route` | complete route: laccase_diphenol, or both Asp-melanin steps (equals `L_nontyr` now) | 250 of 23,376 (1.1 %) |
| `L_hit_any` | (unchanged) | 14,674 of 23,376 (62.8 %) |
| `route_pks_thn` | all placed steps of yaml route pks_thn (thn_synthase, scytalone_dehydratase, t3hn_reductase) | 1,968 of 23,376 (8.4 %) |
| `route_pks_hexaketide` | (hexaketide_pks, scytalone_dehydratase, t3hn_reductase) | 1 of 23,376 (0.0 %) |
| `route_pks_heptaketide` | (heptaketide_pks, scytalone_dehydratase, t3hn_reductase) | 0 of 23,376 (0.0 %) |
Old values for D_any, D_route, L_any, L_dopa, L_route, route_pks_thn, route_pks_hexaketide: 10,992 (47.0 %), 1,892 (8.1 %), 14,449 (61.8 %), 14,434 (61.7 %), 14,439 (61.8 %), 1,892 (8.1 %), 0.

Table 5 caption, sentence to replace: "`D_pks` is the "any DHN PKS" column: the three PKS genome counts sum to 5,815 and the union is 5,523 genomes (`tables/pks_union.tsv`)." Stays (5,815 and 5,523, MEASURED `tables_relabel/pks_union.tsv`).

Old headline paragraph: "**Headline rules (PROPOSED): `D_pks` and `L_route`.** Reason: every yaml DHN route starts with a PKS step, ... **I chose the headline after seeing that `D_route` is nearly empty outside route (a)** (Table 5: 1,892 genomes for `pks_thn`, 0 for the hexaketide and heptaketide routes). That choice is made with hindsight, and the strict result stays in the tables."
New: "... (Table 5: 1,968 genomes for `pks_thn`, 1 for the hexaketide route and 0 for the heptaketide route). ... **Decision for the owner:** with `tyrosinase` family present, `L_route` (250 genomes) no longer has the tyrosinase family in it. The headline pair is kept as `D_pks` and `L_route` in this draft because the rule definitions were not changed, only the labels. The table 'tyrosinase family counted' (`tables_mco_only/`) is kept as a contrast."

Old "Why `D_route` is small" paragraph: "1,214 genomes have `heptaketide_pks`, `ayg1`, `t4hn_reductase` and `scytalone_dehydratase` placed, and 0 of them has a placed `t3hn_reductase`. For the hexaketide route the numbers are 491 and 0. For route (a), 2,593 genomes have `thn_synthase`, `t4hn_reductase` and `scytalone_dehydratase`, and 1,892 of them also have `t3hn_reductase`. The `t3hn_reductase` target holds 2,187 Sordariomycetes genomes of its 2,199 genomes."
New: "1,219 genomes have `heptaketide_pks` and `scytalone_dehydratase` placed, and 0 of them has a placed `t3hn_reductase`. For the hexaketide route the numbers are 559 and 1. For route (a), 2,713 genomes have `thn_synthase` and `scytalone_dehydratase`, and 1,968 of them also have `t3hn_reductase`. The `t3hn_reductase` target holds 2,187 Sordariomycetes genomes of its 2,199 genomes (unchanged)." (computed from `genome_calls.mcoonly.tsv`; the 1,214 and 491 of the old text counted `ayg1` and `t4hn_reductase`; the 2,593 is not recomputed; the new 2,713 is MEASURED. UNVERIFIED: the old 491 is not re-derived here.)

6.3 Table 6, headline block (new; the other blocks are in `tables_relabel/sensitivity_four_class.tsv`; the full new table was generated, values below):
| `D_pks` / `L_route` | species, any genome positive | 7,387 | 1,858 | 20 | 0 | 5,509 |
| `D_pks` / `L_route` | species, all genomes positive | 7,387 | 1,807 | 17 | 0 | 5,563 |
| `D_pks` / `L_route` | species with one genome | 5,545 | 1,400 | 12 | 0 | 4,133 |
| `D_pks` / `L_route` | genomes | 23,376 | 5,523 | 250 | 0 | 17,603 |
| `D_any` / `L_any` | species, any genome positive | 7,387 | 2,967 | 19 | 15 | 4,386 |
| `D_any` / `L_any` | species, all genomes positive | 7,387 | 2,891 | 16 | 10 | 4,470 |
| `D_any` / `L_any` | species with one genome | 5,545 | 2,146 | 11 | 8 | 3,380 |
| `D_any` / `L_any` | genomes | 23,376 | 10,139 | 249 | 22 | 12,966 |
| `D_route` / `L_route` | species, any genome positive | 7,387 | 703 | 20 | 0 | 6,664 |
| `D_route` / `L_route` | species, all genomes positive | 7,387 | 661 | 17 | 0 | 6,709 |
| `D_route` / `L_route` | species with one genome | 5,545 | 515 | 12 | 0 | 5,018 |
| `D_route` / `L_route` | genomes | 23,376 | 1,968 | 250 | 0 | 21,158 |
| `D_pks` / `L_nontyr` | (same as `D_pks` / `L_route`) | | | | | |
| `D_route_ox` / `L_route` | species, any genome positive | 7,387 | 28 | 20 | 0 | 7,339 |
| `D_route_ox` / `L_route` | species, all genomes positive | 7,387 | 22 | 17 | 0 | 7,348 |
| `D_route_ox` / `L_route` | species with one genome | 5,545 | 20 | 12 | 0 | 5,513 |
| `D_route_ox` / `L_route` | genomes | 23,376 | 82 | 250 | 0 | 23,044 |
| `D_hit_any` / `L_hit_any` | all four rows | unchanged | | | | |
Each row sums to its n (checked by the script `summarise_calls.py`, which writes `n`).

Bullets under Table 6, old and new:
- Old: "**Collapse rule.** Under the headline, `any` and `all` differ by 17 species in DHN only (133 and 150), by 68 in both (1,725 and 1,657) and by 55 in neither (2,596 and 2,651). 5,545 of the 7,387 species have one searched genome, so the collapse matters for 1,842 species."
  New: "Under the headline, `any` and `all` differ by 51 species in DHN only (1,858 and 1,807), by 3 in L-DOPA only (20 and 17), by 0 in both and by 54 in neither (5,509 and 5,563). 5,545 of the 7,387 species have one searched genome, so the collapse matters for 1,842 species." (1,858 - 1,807 = 51; 5,563 - 5,509 = 54.)
- Old: "**Pathway rule.** "Both" ranges from 0 (`D_pks / L_nontyr`) through 689 (strict route) and 1,725 (headline) to 2,949 species (wide rule). "DHN only" ranges from 2 to 1,858 species."
  New: ""Both" is 0 under the headline, the strict route and `D_route_ox`, and 15 under the wide rule. "DHN only" ranges from 28 (`D_route_ox`) to 2,967 species (wide rule)."
- Old: "**Search-hit level versus placed level.** The wide placed rule and the search-hit rule differ by 175 species in "both" (2,949 and 3,124) and by 56 in "L-DOPA only" (1,714 and 1,610). ..."
  New: "The wide placed rule and the search-hit rule now differ by 3,109 species in "both" (15 and 3,124) and by 1,591 in "L-DOPA only" (19 and 1,610). The difference is the tyrosinase family and `t4hn_reductase` and `ayg1`, which are hits here and not placed calls. This is a count comparison; it does not show that the placed calls are right." (3,124 - 15 = 3,109; 1,610 - 19 = 1,591.)
- Old: "**The 5 re-annotated genomes.** Dropping them changes the headline genome counts from 316 / 9,232 / 5,207 / 8,621 to 316 / 9,232 / 5,207 / 8,616 (n 23,371) and the species counts from 2,596 to 2,594 neither (n 7,385; ...)"
  New: "Dropping them changes the headline genome counts from 5,523 / 250 / 0 / 17,603 to 5,523 / 250 / 0 / 17,597 (n 23,370) and the species counts from 5,509 to 5,507 neither (n 7,385)." (from `tables_relabel/primary_without_5_reannotated.tsv`. The old text says n 23,371; the new file gives n 23,370 for the genome row. I did not find why the old text has 23,371; UNVERIFIED. Check before use.)

Figure 3 caption sentence to replace: "the strict rule moves 1,036 species from "both" to "L-DOPA only" because it needs `t3hn_reductase`. The `D_pks / L_nontyr` pair shows how much of the L-DOPA column is the tyrosinase family: without it, "L-DOPA only" is 20 species and "both" is 0." New: delete both sentences (the figure must be redrawn with `fig_melanin.py` on `tables_relabel`; not done here, so figure 3 and figure 1 are out of date: they still show the tyrosinase and `t4hn_reductase` columns as placed).
By-clade tables (`four_phylum`, `four_class`, `four_order`, `dominant`): regenerate from `tables_relabel/four_class_by_*.tsv`. Ascomycota: species 1,857 DHN only, 11 L-DOPA only, 0 both, 3,287 neither; genomes 5,522, 35, 0, 13,646. Basidiomycota: species 0, 9, 0, 1,646; genomes 0, 215, 0, 3,027. The `dominant` block and the class and order tables were not read here.

Table 3 (phylum steps): only the `mco_abr1` column changes: Ascomycota 1,897 (9.9) to 1,647 (8.6); all searched genomes 1,897 (8.1) to 1,647 (7.0). The percents: 1,647 / 19,203 = 8.58 and 1,647 / 23,376 = 7.05 (computed here). Class table (`step_presence_by_class.tsv`): `mco_abr1` Eurotiomycetes 1,638 to 1,463, Lecanoromycetes 207 to 133, no-label 1 to 0. Section 5 text and Figure 1 need the same change. Section 6.4 and Table 8: no change (the 5 re-annotated genomes have no placed call).

6.5 bullet, old: "It does not separate tyrosinase from other members of the tyrosinase family (section 4.1). L-DOPA only = 2,933 species is mostly "tyrosinase family placed"."
New: "`tyrosinase` is family present and is not counted. L-DOPA only = 20 species under the headline rule."

### 4.5 Melanin section 7

Callout `## Limits of this section`, bullet 1. Old: "Only placed steps are modelled. `hppd` is "family present" and is excluded. Three L-DOPA steps are not modelled, because fewer than 5 genus tips have them present (`laccase_diphenol` 1, `asp_melanin_tyrosinase` 0, `aspulvinone_e_synthase` 0). The 5-tip rule is PROPOSED."
New: "Only placed steps are modelled. `t4hn_reductase`, `ayg1`, `tyrosinase`, `hppd` and `hmga` are "family present" and are excluded. The three remaining L-DOPA steps are not modelled, because fewer than 5 genus tips have them present (`laccase_diphenol` 1, `asp_melanin_tyrosinase` 0, `aspulvinone_e_synthase` 0). So only the DHN set is modelled. The 5-tip rule is PROPOSED."
Bullet 2. Old: "The `ayg1`, `mco_abr1`, `tyrosinase` and `hmga` calls are close to search hits: placed target equals nearly all candidates. For those steps a "loss" is an absent call."
New: "The `mco_abr1` call is close to a search hit: the placed target holds all 1,918 candidates before the Fet3 removal and 1,664 after it. For this step a "loss" is an absent call. `mco_abr1` is modelled without the 254 proteins that also hit the Fet3 HMM (owner ruling 2026-11-29; record file in `results/gainloss/melanin_dhn_v2/`). `laccase_abr2` carries a leaf-set flag (median Jaccard 0.317)."
Bullet 4. Old: "`hmga` was modelled before the owner set it to "family present" (decision 15). Its row is in the results folder. It is not interpreted here."
New: "`hmga` and `tyrosinase` were modelled before they were set to "family present" (`results/gainloss/melanin_ldopa/`). Those rows are not interpreted here."
Bullet 5. Old: "...ARD beat ER for all 13 modelled steps, so gain counts depend heavily on the model ..." New: "ARD beat ER for all 7 modelled steps" (MEASURED, `melanin_dhn_v2/summary_steps.tsv`, `model_lower_AIC`; `mco_abr1` AIC_ER 432.9, AIC_ARD 274.0, delta -158.9; the old run had 506.8 and 313.8).

Table `### DHN melanin` (new):
| `thn_synthase` | 6 | 36 | 25 |
| `hexaketide_pks` | 0 | 43 | 143 |
| `heptaketide_pks` | 2 | 0 | 3 |
| `t3hn_reductase` | 0 | 18 | 19 |
| `scytalone_dehydratase` | 16 | 44 | 30 |
| `laccase_abr2` | 7 | 39 | 458 |
| `mco_abr1` | 1 | 45 | 106 |
(rows of `t4hn_reductase` 4/76/27 and `ayg1` 14/66/27 removed.)

Old paragraph: "**Five of 72 co-event tests have q below 0.05 against the prevalence-matched null.** Co-loss of `t4hn_reductase` with ... Co-gain of `t4hn_reductase` with `scytalone_dehydratase` is 4 against 0.11. The BH q is over 144 tests. With N = 2,000 the q cannot go below 0.036 for two tests at the p floor."
New: "**No co-event test has q below 0.05 against the prevalence-matched null (0 of 84; smallest q 0.866).** The five earlier results all involved `t4hn_reductase`, which is not modelled now (family present, target region in 48 of 100 bootstrap trees); they are not results of this set. The BH q is over 84 tests. Co-loss of `hexaketide_pks` with `mco_abr1` is 8 branches against a null mean of 1.91 (q 0.866) and of `laccase_abr2` with `mco_abr1` 5 against 0.92 (q 0.866); neither is significant. Under the tree-blind permutation test (10,000 permutations, BH q over 84 tests) four pairs have q below 0.05: co-loss of `thn_synthase` with `t3hn_reductase` (4 branches, q 0.0026) and with `scytalone_dehydratase` (13, q 0.0026), co-loss of `hexaketide_pks` with `scytalone_dehydratase` (7, q 0.0051) and co-gain of `scytalone_dehydratase` with `mco_abr1` (1, q 0.047). None of them has q below 0.05 under the matched null (q 1.000, 0.866, 0.866 and 0.233). The permutation test ignores the tree-aware null; read the matched null.
Old paragraph: ""Any DHN PKS" is present in 402 of 1,609 tips (7 gains, 41 losses). Its co-loss with `t4hn_reductase` is 21 against 3.85 (q 0.014), and with `ayg1` 17 against 3.24 (q 0.025), over 84 tests. `heptaketide_pks` (9 present tips) shares no event. Pagel: 36 of 36 pairs ran, 29 with p below 0.05, 3 fits did not converge. ..."
New: ""Any DHN PKS" is present in 402 of 1,609 tips (7 gains, 41 losses; unchanged). The two co-losses it had (with `t4hn_reductase` and `ayg1`) are gone with those steps. Matched null over 40 tests: 0 with q below 0.05 (smallest q 0.107). Permutation test (40 tests): co-loss with `scytalone_dehydratase` 15 (q 0.0032), `laccase_abr2` 6 (q 0.0032), `mco_abr1` 6 (q 0.010), `t3hn_reductase` 4 (q 0.030). `heptaketide_pks` (9 present tips) shares no event (no test of the 7-step matched null has q below 0.05). Pagel was not run (owner decision 2026-11-30)."
Figure captions: replace the old figures by `figures/out/gl_melanin_dhn_v2_counts.png` and `figures/out/gl_melanin_dhn_v2_coevents_null_matched.png` (any-PKS: `gl_melanin_dhn_v2_anypks_coevents_null_matched.png`). New caption for the co-event figure: "DHN co-events against the prevalence-matched null. This figure is evidence that no pair of the 7 placed steps exceeds the null after BH correction (0 of 84 tests with q below 0.05). It is not evidence of a mechanism." Counts figure: the subtitle line is cut at the right edge by the existing figure script (not fixed). The tree figure `gl_melanin_dhn_v2_tree.png` is in `wt_gainloss_mm`.
Section `### L-DOPA melanin`. Old: "`tyrosinase` is present in 1,146 tips (14 gains, 47 losses, 68 uncertain). Only one step is modelled as a pigment step, so no co-event test is possible for L-DOPA. A species comparison with the tyrosinase-free column is in section 6."
New: "No L-DOPA step is modelled: `tyrosinase` is family present, and the three placed L-DOPA steps have 1, 0 and 0 present genus tips (fewer than 5). The earlier tyrosinase run (1,146 present tips, 14 gains, 47 losses, 68 uncertain) is kept in `results/gainloss/melanin_ldopa/` and is not interpreted. The species comparison for L-DOPA is in section 6."
Negative results. Old: "- No heptaketide co-event. Three DHN Pagel fits did not converge (reason UNVERIFIED)." New: "- No heptaketide co-event and no matched-null co-event (0 of 84). Pagel was not run for the 7-step set (owner decision 2026-11-30)." Old: "- Not done: ... a BUSCO check of the co-loss tips, why `t4hn_reductase` carries the signal, the effect of PKS sampling on these counts." New: "- The co-loss signal of `t4hn_reductase` is gone as a result for this report (the step is family present). The BUSCO check of 2026-11-29 (`2026-11-29-t4hn-busco-check.md`) found that its co-loss with thn_synthase, ayg1 and mco_abr1 survives a BUSCO 90 filter and that with laccase_abr2 does not (matched null, N = 2,000); that result belongs to the family-present step and is not repeated here. Not done: a larger N for the DHN null; the effect of PKS sampling on these counts."

### 4.6 Mycosporine top callout

Old (bullet 4): "Only one step has a tree placement that separates anything: `omt`, and only as a **single-reference placement**. The step has 2 references. The placement used the *Phaffia* OMT alone as the target and put the *Nostoc* MysB in the tree as a named leaf. The target is a region of a tree, bounded by 3 decoys and 6 outgroups. **It is not a set of tested mycosporine O-methyltransferases** (owner decision 5 of 2026-11-25)."
New: add after the last sentence: "Owner ruling 2026-11-29: `omt` is labelled `target` again (single-reference placement, old omt_v2 tree; percent values from that tree). Leaf-set flag: on the rebuilt 50-leaf tree the target leaf set is not stable (median Jaccard 0.09; 0.93 on the old tree)."
Old (bullet 5): "`ddgs` is placed, but 8,864 of 8,865 candidates fall in the target. The placement shows that the candidates lie near the references. It does not separate DDGS from other members of the family."
New: add: "The `ddgs` target holds 133 of 156 tree leaves (85.3%) and the region exists in 98 of 100 bootstrap trees (old tree; 50 of 50 on the rebuilt tree), so it is `target` by the rule; it keeps the dagger."
(If the earlier re-check bullet of 2026-11-28 in `wt_pigment` ("read `omt` as family present") has been merged into this report, replace its last sentence "**Owner decision, 2026-11-28: read `omt` as "family present", not as a placed call.**" by "**Owner ruling 2026-11-29: `omt` is read as `target` again (single-reference placement, old tree), with a leaf-set flag on the rebuilt tree.**" The wt_melanin copy of REPORT.md does not contain that bullet.)
Findings bullet 8 (`## 1`), "Gain and loss (section 8) covers `ddgs` and `omt` only. Co-loss is 79 branches against a matched null mean of 16.68 (q 0.002), but 73 of the 79 are tip edges ...": no change. All numbers unchanged (calls identical).

### 4.7 Mycosporine section 8

Callout bullet 1. Old: "Only `ddgs` and `omt` are modelled. `ddgs` is placed, but 8,864 of 8,865 candidates are in the target, so its call is close to a search hit. The `omt` target is one tree region from one reference, not a tested enzyme. `atp_grasp_ligase` is a search-hit step and is not modelled."
New: same, with one added sentence: "`omt` is `target` by owner ruling of 2026-11-29 (old omt_v2 tree) with a leaf-set flag on the rebuilt tree (median Jaccard 0.09)."
Everything else in section 8 is unchanged. The calls were regenerated from the same assigned files and are identical (`cmp`), so ARD gains, losses, uncertain branches, the null and Pagel stand: ddgs 8, 139, 111; omt 3, 152, 93; co-loss 79 against 16.68, q 0.002 (`results/gainloss/mycosporine_relabel_check/RUN.md`).

## 5. Problems

- The SLURM account CPU limit (AssocGrpCpuLimit) held all null and Pagel jobs in PENDING for the whole session (other workflows of the account use the limit). I did not run the heavy R jobs on the session node (not allowed as a work-around). The ASR and event run (about 1 min each) was run on the session node before this was clear. Those two runs produced `primary.rds`, `co_events.tsv` and the rest; they are the same script as the SLURM version.
- The old report says n 23,371 for the genome counts without the 5 re-annotated genomes; the new table says 23,370 (section 4.4). Not resolved.
- Figures 1 and 3 of the melanin report were not redrawn (they still show the earlier labels). The DHN gain/loss figures were redrawn (section 4.5).
- `reports/melanin/tables_mco_only/` and `tables_relabel/` hold the generated tables; the `<!-- BEGIN ... -->` blocks of REPORT.md were not regenerated (`make_report_tables.py` edits REPORT.md in place, which was not allowed).

## 6. Unverified

- That the owner means the same Fet3 set in the melanin run (record file applied as is).
- The old n 23,371 (section 4.4); the old 491 of the hexaketide route.
- Whether the dagger rule fits `mco_abr1` after the removal (1,664 of 1,918 candidate rows are target-and-kept, 86.8%; the target on the tree still holds 1,918 of 1,918).
- `omt` and `ggpp_synthase` leaf-set numbers are from earlier notes of `wt_pigment`, not recomputed.

## 7. Decisions for the owner

1. Headline rule pair in section 6 now that `tyrosinase` is family present: keep `D_pks`/`L_route` (250 genomes positive for L-DOPA) or define a family-level L-DOPA rule.
2. Dagger on `mco_abr1` after the removal (target holds all candidates on the tree; 86.8% after the 254 are removed).
3. Whether to rerun the BUSCO filter or any t4hn check as a record (no longer needed for the placed set).
4. Whether the figure 1 and figure 3 of the melanin report are redrawn under the new rule definitions.
5. None needed for laccase_abr2 x mco_abr1 and hexaketide_pks x mco_abr1: matched-null q 0.866 each, not significant.
