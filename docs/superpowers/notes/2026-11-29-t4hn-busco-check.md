# t4hn_reductase co-loss and BUSCO completeness

Date: 2026-11-29. Read-only analysis of the DHN gain/loss run. MEASURED unless marked UNVERIFIED. Calls are PROVISIONAL (as in the source run). Tables are in `2026-11-29-t4hn-busco-check/` next to this note. Scripts used (copies; the originals were not edited) are in `2026-11-29-t4hn-busco-check/scripts/`.

## Question

The DHN gain/loss run (`DeltaGain_Fungi_wt_gainloss_mm`, branch `pathway-census-gainloss-melanin-myco`, `results/gainloss/melanin_dhn/`) reports co-loss of `t4hn_reductase` with four other steps above the matched null (thn_synthase, ayg1, laccase_abr2, mco_abr1; q floor 0.036 at N = 2,000). A missing protein can be a real loss, an incomplete assembly or a gene prediction gap. Owner decision: check the absent tips against a completeness measure.

## Limits to read first

- BUSCO is one marker set, `fungi_odb12` (1,122 markers), for every genome. Budding yeasts score low under it (Saccharomycetes median 75.4%, from `Fungi_BFD_runs/docs/NOTES_TO_FOLLOW.md` and the owner-decisions note of 2026-11-23). Whether this is a marker-set effect or poor assemblies is UNVERIFIED. A threshold of 90 removes all 43 Saccharomycetes and all 67 Pichiomycetes genus representatives (class table over 1,620 searched reps; 108 of these 110 are among the 1,609 tips in the tree).
- BUSCO completeness measures the whole genome or proteome. It does not show whether one gene (t4hn_reductase) is missing from a complete genome. A tip with high BUSCO can still have a gene prediction gap for one gene. This check cannot rule that out.
- The filter test removes tips and so changes the tree, the prevalence of each step and the null. It is a sensitivity check, not a correction.
- The matched null was run for threshold 90 only (N = 2,000). Thresholds 80, 70 and a lineage-relative rule were run with the permutation test only (cheap). See section 4.

## 1. BUSCO data in BFD

| item | path | what | coverage of the 1,609 tips |
|---|---|---|---|
| genome mode | `Fungi_BFD_runs/tables/busco_genome.parquet` (23,582 rows; manifest `tables/_manifest/busco_genome.json`, built 2026-11-06) | columns `ASMID, complete_pct, single_pct, duplicated_pct, fragmented_pct, missing_pct, n_markers, lineage`; `lineage` = `fungi_odb12` in all 23,582 rows; `n_markers` = 1,122 | 1,609 of 1,609 (via `genus_representatives.tsv`) |
| protein mode | `Fungi_BFD_runs/results/genome_stats/BUSCO_protein/<bucket>/<LOCUSTAG>.BUSCO_summary.fungi_odb12.txt` (BUSCO 6.1.0, "mode: proteins"; 23,383 files) | one summary per proteome, not in a parquet table | 1,607 of 1,609 (2 tips have no usable summary) |
| rep table | `BFD_dashboard/atlas_data/phylo/genus_representatives.tsv` (1,654 rows), column `busco_complete` | equals genome-mode `complete_pct`; it matched `busco_genome` for all 1,650 reps that join through `species.parquet` (max difference 0.0); 4 reps did not join and were not compared | 1,609 of 1,609 |
| not used | `tables/BUSCO.csv.gz` (6,676 lines) | stale table; it lacks many genomes (see `Fungi_BFD/nextflow/docs/DIVERGENT_REPRESENTATIVE_RNASEQ_PLAN.md`) | not checked |

`species.parquet` has a `BUSCO_LINEAGE` column; I did not tabulate it. The other table with assembly quality is `asm_stats.parquet`; I did not use it.

Per-tip genome rule: the tips of the 1,613-tip tree are the genus representatives (`LOCUSTAG` in `genus_representatives.tsv`; 1,654 reps, 1,643 tips in the source FastTree tree, 30 Microsporidia dropped, 1,613 left; 1,609 have data for all steps, 4 are NA). The gain/loss run uses the calls of that one genome per tip (`make_calls_table.py --reps ...`; `calls.tsv` key `locustag`). How the genus representative itself was chosen upstream (BFD_dashboard) is UNVERIFIED; I did not read that rule. BUSCO values below are those of the same genome.

## 2. BUSCO completeness by tip group (genome mode, `complete_pct`)

Tips: the 1,609 tips with data. "Other present" means at least one of the 8 other DHN steps is present. Full table (also protein mode and the other co-lost steps): `busco_by_tip_group.tsv`. Event groups: `busco_event_groups.tsv`.

| group (t4hn_reductase) | n tips | median | Q1 | Q3 | below 80 | below 90 |
|---|---|---|---|---|---|---|
| present | 612 | 99.2 | 98.7 | 99.6 | 11 (1.8%) | 47 (7.7%) |
| absent, at least one other step present | 102 | 98.8 | 94.45 | 99.5 | 6 (5.9%) | 18 (17.6%) |
| absent, no step present | 895 | 96.9 | 87.55 | 99.05 | 99 (11.1%) | 262 (29.3%) |
| tip with a t4hn_reductase tip-loss event (ARD, primary root) | 57 | 98.6 | 89.2 | 99.3 | 5 (8.8%) | 16 (28.1%) |
| tip-loss of t4hn_reductase and tip-loss of at least one of the 4 partners | 35 | 98.8 | 90.25 | 99.3 | 3 (8.6%) | 9 (25.7%) |

Same groups in protein-mode BUSCO (`prot_complete`): present median 98.6 (below 80: 3.3%, below 90: 11.4%); absent with other present median 97.15 (11.8%, 24.5%); tip-loss tips median 94.1 (14.0%, 36.8%).

Other co-lost steps, "absent with at least one other step present" against "present" (genome mode, median; share below 90):

| step | present: n, median, below 90 | absent with other present: n, median, below 90 |
|---|---|---|
| thn_synthase | 348, 99.3, 11.8% | 366, 99.1, 6.6% |
| ayg1 | 577, 99.2, 7.8% | 137, 99.0, 14.6% |
| laccase_abr2 | 98, 99.3, 6.1% | 616, 99.2, 9.6% |
| mco_abr1 | 84, 97.4, 31.0% | 630, 99.2, 6.2% |

Reading:
- t4hn_reductase-absent tips have lower BUSCO than t4hn_reductase-present tips (median 98.8 against 99.2; share below 90: 17.6% against 7.7%). Mann-Whitney p = 6.9e-05 (genome mode) and 2.7e-06 (protein mode); unadjusted, exploratory.
- The difference is partly class composition. Within the four classes with at least 5 tips in both groups the medians are close and no test reaches 0.05 (Eurotiomycetes p = 0.10, Lecanoromycetes p = 0.061, Leotiomycetes p = 0.32, Sordariomycetes p = 0.58; `busco_within_class.tsv`, unadjusted). Lecanoromycetes have low BUSCO (median 93.45 in the present group) and are over-represented among absent tips (28 of 102 absent against 106 of 612 present). This is not a test of causes.
- For thn_synthase, laccase_abr2 and mco_abr1 the absent tips do not have lower BUSCO than the present tips. For mco_abr1 the present group (84 tips) has the lower median.
- Most absent tips are not low-BUSCO: 84 of 102 t4hn-absent tips with another step present are at or above 90 (genome mode).

## 3. Shared-loss test with and without a completeness filter

Method (copies of the original scripts run in `$SCRATCH`; originals not edited):
1. `bin/filter_calls_busco.py --min-busco T` on `results/gainloss/melanin_dhn/calls.tsv` with genome-mode `busco_complete`. Tips below T get NA for every step.
2. `bin/run_gainloss_roots.R` with the same tree (`tree.noMicrosporidia.nwk`), `--roots Blastocladiomycota,Chytridiomycota`, 10,000 permutations.
3. `bin/run_null_sim_models.R` for the prevalence-matched variant (`--match_tol 0.1`, stationary root), 4 tasks of 500 replicates (N = 2,000), seeds as in the source run. `bin/summarise_null_models.R` for the summary.
4. BH q over the 144 all-edge tests (36 pairs, 4 event types), as in the source run. I recomputed q for the unfiltered run from its `null_summary.tsv`: 5 tests below 0.05 and a q floor of 0.036. These match `RUN.md`. A rerun of step 2 on the unfiltered calls gave identical observed counts and p values to the stored `co_events.tsv` (288 of 288 rows).

Threshold 90 removes 327 of 1,609 tips (47 with t4hn_reductase present, 280 absent). 1,282 tips remain. t4hn_reductase losses fall from 76 to 40 (ARD). The Saccharomycetes (43) and Pichiomycetes (67) genus tips are removed in full (class table of 1,620 searched reps, `busco90_filter_by_class.tsv`); Lecanoromycetes lose 66 of 164, Chytridiomycetes 21 of 35.

Matched null, all edges, loss-loss with t4hn_reductase (`colloss_matched_null_unfiltered_vs_busco90.tsv`; "null" = null mean, in brackets the null 2.5 to 97.5 range as stored):

| partner | unfiltered: shared losses vs null mean (q) | threshold 90: shared losses vs null mean (q) |
|---|---|---|
| thn_synthase | 17 vs 3.10 (0.043) | 14 vs 1.15 (0.014) |
| ayg1 | 20 vs 6.01 (0.043) | 16 vs 3.02 (0.014) |
| laccase_abr2 | 9 vs 1.26 (0.043) | 4 vs 0.73 (0.220) |
| mco_abr1 | 17 vs 2.72 (0.036) | 8 vs 0.86 (0.014) |
| scytalone_dehydratase | 9 vs 4.77 (0.676) | 9 vs 2.09 (0.039) |
| hexaketide_pks | 9 vs 3.44 (0.360) | 8 vs 1.65 (0.102) |
| t3hn_reductase | 2 vs 1.37 (1.0) | 1 vs 0.66 (1.0) |
| heptaketide_pks | 0 vs 0.06 (1.0) | 0 vs 0.04 (1.0) |

The q floor of the filtered run is 0.014 (not 0.036). The unfiltered q values (0.043, 0.043, 0.043, 0.036) are the same as in the source `summary_pairs.tsv`. Tests below q 0.05 over all 144: 5 unfiltered, 11 filtered at 90 (`null_summary.busco90.matched.tsv`; the q column in that file is over 288 rows, so use the recomputed q in the comparison table).

## 4. Other thresholds (permutation test only, not the matched null)

Source: `co_events.tsv` of each copy run, primary root Blastocladiomycota, ARD, loss-loss; table `shared_losses_all_filters_permutation.tsv`. The permutation test is the first test of the run, not the headline matched null. q is the BH q stored in that file.

| filter | tips | thn_synthase | ayg1 | laccase_abr2 | mco_abr1 |
|---|---|---|---|---|---|
| none | 1,609 | 17 (q 0.001) | 20 (0.001) | 9 (0.061) | 17 (0.001) |
| below 90 removed | 1,282 | 14 (0.001) | 16 (0.001) | 4 (0.163) | 8 (0.001) |
| below 80 removed | 1,493 | 14 (0.001) | 17 (0.001) | 9 (0.044) | 18 (0.001) |
| below 70 removed | 1,570 | 15 (0.001) | 17 (0.001) | 9 (0.050) | 17 (0.001) |
| lineage-relative (15 points below class median, floor 50) | 1,554 | 14 (0.001) | 17 (0.001) | 9 (0.050) | 18 (0.001) |

Cell format: shared losses (q). Under the permutation test laccase_abr2 is already above q 0.05 without a filter.

## 5. What the data support

- The co-loss of t4hn_reductase with thn_synthase, ayg1 and mco_abr1 survives a BUSCO filter at 90 under the matched null (N = 2,000): 14, 16 and 8 shared losses against null means of 1.15, 3.02 and 0.86, q 0.014 each. The permutation test gives the same result at thresholds 70, 80 and with the lineage-relative rule.
- The co-loss with laccase_abr2 does not survive at 90 under the matched null (4 shared losses against 0.73, q 0.22). It stays at 9 shared losses at thresholds 70, 80 and the relative rule under the permutation test, where the q is 0.044 to 0.050. I did not run the matched null for those thresholds, so the laccase_abr2 result at 70 and 80 under the matched null is UNVERIFIED.
- The number of shared losses with mco_abr1 falls from 17 to 8 at threshold 90 and the number with laccase_abr2 from 9 to 4. The null mean also falls. The data do not say why. Part of the shared losses is in tips or clades removed at 90 (the removed set includes 16 of the 57 t4hn_reductase tip-loss tips).
- t4hn_reductase-absent tips have lower BUSCO than present tips (section 2). Part of this difference is lineage composition; within four classes no test reaches 0.05. A small effect of incomplete genomes on the loss counts cannot be excluded.
- Threshold 90 also removes all yeasts, whose low score may be a marker-set effect (UNVERIFIED). The result at 90 is therefore a result on a subset of the tree (1,282 tips), not on the tree as run.
- This check does not test gene prediction gaps in complete genomes. A protein-versus-genome search for t4hn_reductase in the assemblies of the loss tips (tblastn of the references against the genome) is not done here.

## Not done here

- Matched null for thresholds 80, 70 and the relative rule (each about 2 h on 4 CPUs).
- The stationary-root variant of the null for the filtered run.
- Protein-mode BUSCO as the filter (it was only tabulated).
- Pagel tests on the filtered data.
- tblastn or other gene-level checks of t4hn_reductase in the loss tips.
- Tips with a count of shared loss events by tip: the shared-loss counts are event counts on edges of the pruned tree, not tip counts.

## Problems

- The tree has 1,613 tips; 1,609 have data. `calls.tsv` has 1,620 rows with `searched = 1` and `dropped_phylum = 0`. 11 of these are not in the tree and were excluded from all counts above (they are in the class table `busco90_filter_by_class.tsv`, which counts 1,620 searched reps).
- The null at threshold 90 took 7,248 to 7,266 s per task for tasks 1 and 4 (14.5 s per replicate, 4 tasks in parallel on a node with a load average near 60). The source run took 9.74 s per replicate for task 1. The other two tasks finished later; times are in `f90/null_*` logs in `$SCRATCH` (not kept).
- Mann-Whitney tests are unadjusted and exploratory.
- Per-tip table of calls and BUSCO values: `2026-11-29-t4hn-busco-check/tips_busco_calls.tsv.zst` (zstd).
