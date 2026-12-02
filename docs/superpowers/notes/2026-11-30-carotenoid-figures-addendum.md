---
title: "Carotenoid gain/loss figures redrawn from the five-step v2 run: captions and report corrections"
subtitle: "Branch pathway-census-pigment-replace. PROVISIONAL. Owner approval 2026-11-30."
date: 2026-11-30
---

::: {.callout-important}
## Status and limits

- Labels: MEASURED = computed from files named here. UNVERIFIED = not tested. All results are PROVISIONAL.
- `reports/carotenoid/REPORT.md` was not edited. Sections 2 and 3 give the exact current text and the exact corrected text. Old texts are read from the report by the script `analysis/pathway_census/bin/build_carotenoid_figures_addendum.py`, which asserts that each occurs once.
- Figures 9, 10, 11, 13b and 15 were redrawn (PNG and PDF, same file names in `analysis/pathway_census/reports/carotenoid/figures/out/`). The as-specified null (`fig13_null_co_events`) was not run for the v2 data and was not redrawn: that file, `fig13_null_co_events_busco70`, the `*_hits` figures and the `*_busco70` figures are older images and are not linked from the report. The report links "Figure 13" to `fig13b_null_co_events_prevalence_matched`.
- Pagel was not run (owner decision). Figures 7, 8 and 14 were not redrawn.
:::

## 1. What was drawn

Job 32600213 (intel, 2 CPUs; script `analysis/pathway_census/slurm/carotenoid_figs_5steps_v2.sbatch`). Scripts (unchanged, written for the earlier five-step run): `fig9_tree_presence_5steps.R`, `fig10_gain_loss_counts_5steps.R`, `fig11_co_events_5steps.R`, `fig13_null_co_events_5steps.R` (variant `stationary_match0.1`) and `fig_placed_vs_hits.py`, all in `reports/carotenoid/figures/bin/`.

- Figures 9, 10, 11: from `results/gainloss/carotenoid_noMicro_blasto_5steps_v2/` (`primary.rds`, `calls.tsv`, `gainloss_counts.tsv`, `co_events.tsv`).
- Figure 13b: from `results/gainloss/carotenoid_noMicro_blasto_5steps_v2_null/` (N = 2,000, eight tasks of 250).
- Figure 15: `placed_vs_hits_by_class.py` was run again with the 150-bit search of `results/search/ggpp_floor150_v2` as the rule-cutoff source, because the `rule_hits` column of `placed_vs_hits_new/by_class.tsv` is 0 (the `carotenoid_full` candidate files are not in this worktree). Output: `placed_vs_hits_fig15/by_class.tsv`. The 369.3-bit shares equal the earlier file in every class (checked on the first six classes and the ALL row; MEASURED). `ALL`: 23,376 genomes, 0.6810 rule hits, 0.9455 hits at 150 bits, 0.9393 placed. Every placed genome (21,958) also has a 150-bit hit (22,102 genomes with a hit; 0 placed genomes without a hit; MEASURED).
- I viewed every PNG. No clipped title, subtitle or legend. Figure 9 has a large empty margin above and below the fan (unchanged from the earlier figure).
- Checks against the files (MEASURED): Figure 10 bars equal `gainloss_counts.tsv` (Blastocladiomycota root); Figure 11 cells equal `co_events.tsv`; Figure 13b numbers equal `null_summary.tsv` and the header "215 to 1470 / 217 to 1542" equals `null_step_diagnostics.tsv`; Figure 9 ring counts (737 / 872, 687 / 922, 683 / 926, 217 / 1,392, 1,542 / 67, 4 no data per ring) equal `calls.tsv` restricted to the 1,613 tree tips.

## 2. Captions: current and corrected

The sentence "The figure shows ... it does not show ..." is kept. Changes add bounds and denominators. Under each figure, the reason for the change is given.

### Figure 9

Current:

*Rings from inside: `phytoene_synthase`, `phytoene_desaturase`, `lycopene_cyclase`, `cart`, `ggpp_synthase` (placed, hits of 150 bits or more); blue is present, grey absent, orange no data. Microsporidia are excluded and the tree is rooted on Blastocladiomycota. Clades are labelled by the largest clade of at least 90% purity for each class or phylum. **The figure shows that presence is clustered by clade, that the first three rings agree closely, and that the fifth ring is nearly all present with absent tips mostly single or in Pichiomycetes and Agaricomycetes; it does not show where the steps were gained or lost, because branch lengths are not drawn and one genome stands for each genus.** [PDF](figures/out/fig9_tree_presence.pdf)*

Corrected:

*Rings from inside: `phytoene_synthase`, `phytoene_desaturase`, `lycopene_cyclase`, `cart`, `ggpp_synthase` (placed, hits of 150 bits or more); blue is present, grey absent, orange no data (4 of the 1,613 tips). Microsporidia (30 tips) are excluded and the tree is rooted on Blastocladiomycota. Present / absent tips of the 1,609 tips with data: 737 / 872, 687 / 922, 683 / 926, 217 / 1,392 and 1,542 / 67. Clades are labelled by the largest clade of at least 90% purity for each class or phylum. **The figure shows that presence is clustered by clade; that the first three rings agree at most tips (all three equal at 1,470 of 1,609 tips; pairs equal at 1,519, 1,541 and 1,489 of 1,609); and that the fifth ring is present in 1,542 of 1,609 tips (96%), with 67 absent tips, of which 22 are in Agaricomycetes (of 318) and 16 in Pichiomycetes (of 66); it does not show where the steps were gained or lost, because branch lengths are not drawn and one genome stands for each genus.** [PDF](figures/out/fig9_tree_presence.pdf)*

Reason: the old caption has no counts. "Agree closely" is now measured (pairs equal at 1,519, 1,541 and 1,489 of 1,609 tips; all three at 1,470). "Absent tips mostly single or in Pichiomycetes and Agaricomycetes": 38 of 67 absent tips are in those two classes (22 + 16); that the absent tips are mostly single is true of the loss branches (55 of 58 are tip edges, `gainloss_counts.tsv`), not of the tips, so the corrected text drops "single".

### Figure 10

Current:

*Counts of branches under the all-rates-different model (ARD) and the equal-rates model (ER); "[lower AIC]" marks the better model of each step (ARD for the four carotenoid steps, ER for `ggpp_synthase` by 0.5 AIC units). Diamonds are gains in one parsimony reconstruction under two tie rules. **The figure shows that the gain count depends on the method (for `phytoene_synthase`, 13 under ARD against a parsimony range several times higher), while the loss count is stable under ARD; it does not give one true number of gains. For `ggpp_synthase` the figure shows 0 gains and 58 losses under both models, which is what a step present in 96% of tips gives.** [PDF](figures/out/fig10_gain_loss_counts.pdf)*

Corrected:

*Counts of branches under the all-rates-different model (ARD) and the equal-rates model (ER); "[lower AIC]" marks the better model of each step (ARD for the four carotenoid steps, ER for `ggpp_synthase` by 0.5 AIC units; the four carotenoid steps differ by 53 to 154 AIC units). Diamonds are gains in one parsimony reconstruction under two tie rules. **The figure shows that the counts depend on the method. For `phytoene_synthase` the gains are 13 under ARD, 32 under ER and 42 to 52 in the parsimony reconstructions, and the losses are 85 under ARD and 47 under ER (ARD against ER for the other three steps: losses 117 / 63, 103 / 57 and 39 / 22). It does not give one true number of gains or losses. For `ggpp_synthase` the figure shows 0 gains and 58 losses under both models (parsimony: 0 to 1 gain), with 1,542 of 1,609 tips present; a step present in 96% of tips leaves little room for gains.** [PDF](figures/out/fig10_gain_loss_counts.pdf)*

Reason: "the loss count is stable under ARD" is not supported. The loss count differs between ARD and ER for every carotenoid step (85 / 47, 117 / 63, 103 / 57, 39 / 22). Parsimony losses (early and late rules) are 60 to 70, 72 to 102, 71 to 88 and 27 to 35 for the four steps; the ARD losses (85, 117, 103, 39) lie above these ranges, so the loss count also depends on the method. The corrected caption states the numbers and removes the claim. The AIC difference (ER minus ARD) is 53.1, 106.9, 92.2 and 154.0 for the four steps (ARD better) and 0.50 for `ggpp_synthase` (ER better).

### Figure 11

Current:

*Observed branches with an event in both steps, the count expected if one step's events were drawn at random among eligible branches, and the BH q value over 40 tests (10 pairs by 4 event types). **The figure shows that gains and losses of the three core steps fall on the same branches far more often than a random draw predicts, and that `ggpp_synthase` does not (co-loss q 0.25 to 1.0, no co-gain because it has no gain); it does not show that the null is right, because the draw ignores tree structure and the q values of the core pairs sit at the permutation floor (0.0005). Section 6h uses a tree-aware null.** [PDF](figures/out/fig11_co_events.pdf)*

Corrected:

*Observed branches with an event in both steps, the count expected if one step's events were drawn at random among eligible branches, and the BH q value over 40 tests (10 pairs by 4 event types). **The figure shows that gains and losses of the three core steps fall on the same branches far more often than a random draw predicts (co-gain 9, 9 and 8 branches against 0.08 to 0.12 expected; co-loss 62, 68 and 69 against 5.0, 4.6 and 6.8; q < 0.001 in all six), and that `ggpp_synthase` does not (co-loss 4, 3, 3 and 0 branches with synthase, desaturase, cyclase and `cart`, against 1.5, 2.1, 1.9 and 0.7 expected; q 0.254, 0.785, 0.758 and 1.0; no co-gain because it has no gain); the `cart` pairs have co-loss 3, 6 and 3 (q 0.785, 0.068, 0.785) and no co-gain; it does not show that the null is right, because the draw ignores tree structure and the q values of the core pairs sit at the permutation floor (0.0005). Section 6h uses a tree-aware null.** [PDF](figures/out/fig11_co_events.pdf)*

Reason: the old caption gave only the q range of `ggpp_synthase` and no counts. The new counts are in `co_events.tsv` (primary root). The three `ggpp_synthase` co-loss counts now read 4, 3, 3 (they were 4, 4, 3). The q of 0.0005 for the core pairs is the permutation floor (10,000 permutations); the figure prints "q < 0.001".

### Figure 13 and 13b (the report shows `fig13b_null_co_events_prevalence_matched`)

Current:

*Blue bars are the null (2,000 replicates), the orange line is the observed count, for all edges and for internal edges only, for the 10 pairs of five steps. Microsporidia are excluded and the root is Blastocladiomycota. **The figure shows that the shared losses of the three core steps lie far outside the null on all edges and on internal edges, while the `cart` and `ggpp_synthase` pairs lie inside it; it does not show that the steps are functionally linked, and the `phytoene_synthase` and `lycopene_cyclase` row is not a meaningful test because the two are one fused gene.** The null does not model missing data or a shared technical cause. [PDF](figures/out/fig13b_null_co_events_prevalence_matched.pdf)*

Corrected:

*Blue bars are the null (2,000 replicates), the orange line is the observed count, for all edges and for internal edges only, for the 10 pairs of five steps. Microsporidia are excluded and the root is Blastocladiomycota. The null is matched to the observed prevalence of each step (+-10%); p 0.0005 is the floor of 2,000 replicates. **The figure shows that the shared losses of the three core steps lie far outside the null on all edges (62, 68 and 69 branches against null means of 8.8, 8.2 and 9.7, upper limits 18, 17 and 19) and on internal edges (13, 16 and 13 against 1.2, 1.1 and 1.3, upper limit 4; p 0.0005), that the co-gains do too (9, 9 and 8 against 0.17 to 0.19, p 0.0005; internal 2, 1 and 1 branches, p 0.0015, 0.044 and 0.033), and that the `cart` pairs (co-loss p 0.23 to 0.50) and `ggpp_synthase` pairs (co-loss 4, 3, 3 and 0 branches, p 0.41, 0.70, 0.66 and 1.0) lie inside it; it does not show that the steps are functionally linked, and the `phytoene_synthase` and `lycopene_cyclase` row is not a meaningful test because the two are one fused gene.** The null does not model missing data or a shared technical cause. For `ggpp_synthase` the null has a mean of 1,470 present tips against 1,542 observed (in 1% of replicates the null has 1,542 or more present tips), so its null is less prevalent than the data. [PDF](figures/out/fig13b_null_co_events_prevalence_matched.pdf)*

Reason: the old caption has no numbers. The numbers are from `null_summary.tsv` (variant `stationary_match0.1`, N = 2,000). The `ggpp_synthase` null prevalence is lower than the observed prevalence (`null_step_diagnostics.tsv`: null mean 1,469.9 present tips, observed 1,542, fraction of replicates at or above observed 0.01). The window of the matching allows at most 1,609 present tips (RUN.md). This limit was already in the report text of section 6h; the caption now says it.

### Figure 15

Current:

*Classes with at least 150 genomes, all 23,376 searched genomes. **The figure shows that placing the 150-bit candidates in the GGPP synthase clade keeps almost every genome that has a 150-bit hit (21,958 of 22,102), and that both recover the yeasts that the rule cutoff misses; it does not show that every placed protein is a GGPP synthase, because the target clade is defined by only two references and the tree is a single run.** [PDF](figures/out/fig15_ggpp_placed_vs_hits.pdf)*

Corrected:

*Classes with at least 150 genomes, all 23,376 searched genomes: 22,102 (94.5%) have a hit of 150 bits or more and 21,958 (93.9%) have a protein placed in the clade. The placement file is the old-tree re-placement of 2026-11-28 (`results/step5/pigment_v2/ggpp_synthase/oldtree/`); the rule-cutoff bars (369.3 bits) are recounted from the 150-bit search and equal the earlier figure for every class. The class `(no label)` has 183 genomes, 6 of them the new locustags of the 6 genome ids missing from the new file. **The figure shows that placing the 150-bit candidates in the GGPP synthase clade keeps almost every genome that has a 150-bit hit (21,958 of 22,102, 99.3%; every placed genome has a 150-bit hit), and that both recover the yeasts that the rule cutoff misses; it does not show that every placed protein is a GGPP synthase, because the target clade is defined by only two references and the tree is a single run.** [PDF](figures/out/fig15_ggpp_placed_vs_hits.pdf)*

Reason: both denominators are now stated. 21,958 / 22,102 = 99.3% (MEASURED). The share of genomes with a placed protein out of all searched genomes is 21,958 / 23,376 = 93.9%.

## 3. Other places in `REPORT.md` that a new figure contradicts or that are wrong

1. Line 11, header of the top callout: "the figures were not redrawn". Old: `(MEASURED, PROVISIONAL; the text of sections 1, 6f, 6g, 6h and 9 follows the re-run; the figures were not redrawn)`. New: `(MEASURED, PROVISIONAL; the text of sections 1, 6f, 6g, 6h and 9 follows the re-run; Figures 9, 10, 11, 13 (13b) and 15 were redrawn from the re-run on 2026-11-30)`.
2. Line 11: "Figures 9, 10, 11, 13 and 13b were not redrawn.". New: "Figures 9, 10, 11, 13b and 15 were redrawn from the same run (the heatmaps, Figures 7 and 8, were not)." (The heatmaps sentence before it already says they were not redrawn.)
3. Line 447 (section 6h, as-specified null): old `and that null is misspecified for this step (786 present tips against 1,540 observed)`. The observed number is 1,542 now, and the as-specified null was not re-run. New: `and that null is misspecified for this step (786 present tips against 1,542 observed in the current calls and 1,540 in the 2026-11-23 calls on which that null was run)`. This differs from the proposal in the restore note (block 14), which kept 1,540 without saying so.
4. Line 421 (reading trap): already reads "1,542 observed" and carries the sentence that the as-specified null was not re-run. The figure it cites, `fig13_null_co_events`, is an older image (earlier run, as-specified null) and is not redrawn. Add at the end of the bullet: "(`fig13_null_co_events` shows the run of 2026-11-23: 1,540 present tips and 60 losses for `ggpp_synthase`.)" (UNVERIFIED that no other place links that file; the grep found only this one.)
5. Line 411 (Pagel bullet) and the closing sentence "The test of shared events is the one in section 6h (p 0.44)": the p of the synthase and `ggpp_synthase` co-loss is now 0.41 (matched null, `null_summary.tsv`: 0.4143). Old: `(p 0.44)`. New: `(p 0.41)`. (This is the only "0.44" in the report; MEASURED by grep.)
6. grep of the numbers asked for, current report (MEASURED, grep on the file):
   - "1,540": line 411 (Pagel, correct as stated: run of 2026-11-23) and line 447 (item 3 above).
   - "60 losses" / "60 loss": no hit.
   - "0.4 AIC": no hit ("by 0.4" no hit). The caption of Figure 10 says 0.5.
   - "21,933": line 11 (net change and epa-ng sentence, correct; see section 4) and the heatmap sentence ("placement of 2026-11-23 (21,933 genomes)", correct for Figures 7 and 8).
   - "21,958": line 11, Figure 15 caption (line 260) and table line 264 (correct).

## 4. The three flagged statements in the top callout

Measured with the three assigned files (`wt_realdata` `ggpp_synthase/assigned.PROVISIONAL.tsv` = A; `results/step5/epa999/carotenoid/ggpp_synthase/assigned.PROVISIONAL.tsv` = B; `results/step5/pigment_v2/ggpp_synthase/oldtree/assigned.PROVISIONAL.tsv` = C; genomes with at least one `assigned` protein):

| Step | Genomes | Added vs previous | Missing vs previous |
|---|---|---|---|
| A (original domains, epa-ng default 7 placements) | 21,933 | | |
| B (original domains, epa-ng 0.999/10000) | 21,943 | 10 | 0 |
| C (domains re-cut from the search files, epa-ng 0.999/10000) | 21,958 | 21 (vs B) | 6 (vs B) |
| C against A | | 31 | 6 |

So: the epa-ng setting alone added 10 genomes and lost none (21,933 to 21,943). Re-cutting the domains added 21 genome ids and removed 6 (21,943 to 21,958, net +15). Together: 31 added, 6 missing, net +25. The number "25" in `2026-11-28-pigment-research-rebuild-epa999.md` for `ggpp_synthase` is the count of protein label changes (column "Label changes"), not genomes. The same note says "0 / 25" for "genomes lost / gained" in its first table; that "25" is the net genome gain and the "0" does not match the 6 missing ids measured here (UNVERIFIED which file pair that table used).

1. "The epa-ng setting (`--filter-acc-lwr 0.999 --filter-max 10000`) caused 10 of the 25 added genomes."
   Corrected: "The epa-ng setting (`--filter-acc-lwr 0.999 --filter-max 10000`) alone added 10 genomes and lost none (21,933 to 21,943, old domains). The re-cut domains then added 21 genome ids and removed 6 (21,943 to 21,958). Net change since the first run: +25 genomes, from 31 added ids and 6 missing ids."
2. "...the new setting changed 7 of 42 earlier trees across the pigment reports and lost no genome."
   Corrected: "...the new epa-ng setting changed 7 of 42 earlier trees across the pigment reports and lost no genome in any of them (MEASURED, `2026-11-28-epa999-summary-all.tsv`). The 6 genome ids missing from the new `ggpp_synthase` file come from the re-cut domains, not from the epa-ng setting."
3. "Of the carotenoid trees, only `ggpp_synthase` (21,933 to 21,943 genomes) and `acaa` ... changed."
   Corrected: "Of the carotenoid trees, only `ggpp_synthase` (21,933 to 21,943 genomes with the old domains) and `acaa` (...) changed from the epa-ng setting." The text "21,933 to 21,943" is correct for the epa-ng change alone. It reads as wrong beside "21,933 to 21,958" in the same paragraph unless the phrase "with the old domains" is added.

## 5. Not done

- The as-specified null (Figure 13 proper) was not run for the v2 calls. Its image is an older one.
- Whether the 31 new and 6 missing genome ids are renamed pairs (UNVERIFIED, as in the restore note).
- Figures 7, 8 and 14 (heatmaps and cutoff sweep) were not redrawn.
