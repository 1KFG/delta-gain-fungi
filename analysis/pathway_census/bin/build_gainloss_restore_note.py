#!/usr/bin/env python3
"""Write the old/new blocks of docs/superpowers/notes/2026-11-29-carotenoid-gainloss-restore.md (file `<note>.blocks`, appended to the hand-written head of the note, then deleted).

Each block is (section, old text, new text). The script asserts that every old text occurs exactly once in
reports/carotenoid/REPORT.md, and asserts the key new numbers against the result files. It does not edit REPORT.md.
Run from analysis/pathway_census with /usr/bin/python3.12.
"""
import csv
import sys

REP = "reports/carotenoid/REPORT.md"
G = "results/gainloss/carotenoid_noMicro_blasto_5steps_v2"
OLDG = "/bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi_wt_realdata/analysis/pathway_census/results/gainloss/carotenoid_noMicro_blasto_5steps"
OUT = "../../docs/superpowers/notes/2026-11-29-carotenoid-gainloss-restore.md"
rep = open(REP).read()


def tsv(p):
    return list(csv.DictReader(open(p), delimiter="\t"))


# ---- checks of the new numbers against files (fail loudly) ----
gc = {(r["root"], r["step"], r["model"]): r for r in tsv(f"{G}/gainloss_counts.tsv")}
g = gc[("Blastocladiomycota", "ggpp_synthase", "ER")]
assert (g["n_present"], g["n_absent"], g["gains"], g["losses"], g["uncertain"]) == ("1542", "67", "0", "58", "0")
assert abs(float(g["delta_AIC_ARD_minus_ER"]) - 0.503) < 0.001 and round(float(g["rate_01"]), 3) == 0.158
ga = gc[("Blastocladiomycota", "ggpp_synthase", "ARD")]
assert round(float(ga["rate_10"]), 3) == 0.158 and float(ga["rate_01"]) < 1e-6
nul = {(r["variant"], r["step_a"], r["step_b"], r["type"], r["scope"]): r for r in tsv(f"{G}_null/null_summary.tsv")}
V = "stationary_match0.1"
for (b, mean, p) in (("phytoene_synthase", 3.33, 0.414), ("phytoene_desaturase", 3.85, 0.705), ("lycopene_cyclase", 3.58, 0.663)):
    r = nul[(V, b, "ggpp_synthase", "loss_loss", "all_edges")]
    assert round(float(r["null_mean"]), 2) == mean and round(float(r["p"]), 3) == p, (b, r)
assert [nul[(V, b, "ggpp_synthase", "loss_loss", "all_edges")]["observed"] for b in ("phytoene_synthase", "phytoene_desaturase", "lycopene_cyclase")] == ["4", "3", "3"]
dg = {(r["variant"], r["step"]): r for r in tsv(f"{G}_null/null_step_diagnostics.tsv")}[(V, "ggpp_synthase")]
assert round(float(dg["null_present_mean"]), 0) == 1470 and round(float(dg["null_gains_mean"]), 1) == 2.5 and round(float(dg["null_losses_mean"]), 0) == 51
co = {(r["root"], r["step_a"], r["step_b"], r["event_a"], r["event_b"]): r for r in tsv(f"{G}/co_events.tsv")}
for b, q in (("phytoene_synthase", 0.254), ("phytoene_desaturase", 0.785), ("lycopene_cyclase", 0.758), ("cart", 1.0)):
    assert round(float(co[("Blastocladiomycota", b, "ggpp_synthase", "loss", "loss")]["q"]), 3) == q, b
ab = tsv(f"{G}/ggpp_synthase_absent_by_class.tsv")
assert sum(int(r["n_absent"]) for r in ab) == 67
le = tsv(f"{G}/ggpp_synthase_loss_edges.tsv")
assert sum(r["edge_type"] == "tip" for r in le) == 55 and sum(r["edge_type"] == "internal" for r in le) == 3

B = []  # (section, [(old, new), ...])


def add(sec, *pairs):
    B.append((sec, pairs))


# ---------------- callout ----------------
add("Top callout, re-check paragraph: the genome count and the stability rule",
    ("and genomes with a protein in the target went from 21,933 to 21,958 of 23,376 (no genome lost).",
     "and the genomes with a protein in the target went from 21,933 to 21,958 of 23,376. This is a net change: 31 genome ids are new and 6 ids are missing from the new file (MEASURED, `ggpp_synthase/oldtree/assigned.PROVISIONAL.tsv` against `wt_realdata` `ggpp_synthase/assigned.PROVISIONAL.tsv`). The 6 missing ids (F3547434, F6D07108, F8B45790, FE41F6C9, FE750E90, FF465DA3) are the 6 locustags that are in `results/search/carotenoid_full` and not in `results/search/ggpp_floor150_v2`; 6 other locustags are the other way round. Whether each pair is one renamed genome was not tested (UNVERIFIED). The 6 new ids are not in `species.parquet`, so they have no class."),
    ("The target clade of the best tree appears in 0 of 100 trees for the old tree, 0 of 50 for the rebuilt tree and 0 of 100 for the larger tree (median Jaccard 0.70, 0.47 and 0.60). Pruning the 80 leaves that switch most often does not change this. So the instability was present before the rebuild.",
     "The exact leaf set of the target clade of the best tree appears in 0 of 100 trees for the old tree, 0 of 50 for the rebuilt tree and 0 of 100 for the larger tree (median Jaccard 0.70, 0.47 and 0.60). A target region exists in 100 of 100 bootstrap trees for the old tree (target 50.7% of the leaves) and 100 of 100 for the larger tree (owner ruling, 2026-11-29; not recomputed here). On the rebuilt tree the target holds 90.4% of the leaves and the median Jaccard is 0.47 (flag). Pruning the 80 leaves that switch most often does not change the exact-leaf-set result."),
    ("The stability rule (owner ruling, 2026-11-28; the exclusivity term was not tested on these two steps): label a step \"target\" only if the target holds at most 90% of the tree's leaves, the target clade of the best tree appears in at least 80% of bootstrap trees, and at least 50% of the step's proteins are exclusive to the step (not also in the target of another step). The second term fails on all six `ggpp_synthase` and `omt_v2` trees. **Owner decision, 2026-11-28: read `ggpp_synthase` as \"family present\", not as a placed call.**",
     "The stability rule (owner ruling, 2026-11-29, final): label a step \"target\" only if (a) the target holds at most 90% of the tree's leaves, (b) a target region exists in at least 80% of the bootstrap trees (not the exact leaf set), and (c) at least 50% of the step's proteins in the target are not in the target of another step. A median Jaccard of the leaf set below 0.5 is a separate flag and does not remove the label \"target\". The carotenoid steps stay \"target\" under this rule. Owner exceptions: `phytoene_synthase_v2` keeps \"target\" although (b) is 74 of 100; the `phytoene_synthase` and `lycopene_cyclase` pair and `cars` and `tsp3` keep \"target\" regardless of (c). **Owner decision, 2026-11-29: `ggpp_synthase` is \"target\" again on the old tree** (target 50.7% of the leaves; target region in 100 of 100 bootstrap trees; median Jaccard 0.70), and it returns to the gain and loss analysis (sections 6g and 6h). The rebuilt 50-replicate tree fails (a) (90.4%) and carries the Jaccard flag (0.47). The `omt_v2` trees are not covered here (melanin report)."),
    ("The heatmaps (section 6d) and the gain and loss figures (sections 6g and 6h) still use the old-tree target, and were not redrawn.",
     "The heatmaps (section 6d) use the placement of 2026-11-23 (21,933 genomes) and were not redrawn. The gain and loss analysis (sections 6g and 6h) was re-run with the current placement files (`ggpp_synthase`: old-tree re-placement, 21,958 genomes; the four other steps: epa-ng 0.999/10000) in `results/gainloss/carotenoid_noMicro_blasto_5steps_v2/`. Figures 9, 10, 11, 13 and 13b were not redrawn."))

# ---------------- section 1 ----------------
add("Section 1, fifth-step bullet",
    ("It is present in 1,540 of 1,609 tips with data (96%), with 0 gains and 60 losses. Its co-loss with the three core steps (3 to 4 branches, all tip edges) has p 0.44 to 0.68 against a prevalence-matched null. The core result is unchanged: 62 to 69 shared losses against a null mean of 8 to 10 (section 6h).",
     "It is present in 1,542 of 1,609 tips with data (96%), with 0 gains and 58 losses. Its co-loss with the three core steps (3 to 4 branches, all tip edges) has p 0.41 to 0.70 against a prevalence-matched null. The core result is unchanged: 62 to 69 shared losses against a null mean of 8 to 10 (section 6h)."))

# ---------------- section 6d ----------------
add("Section 6d",
    ("Saccharomycetes 94%, Pichiomycetes 82%. 1,274 genomes still have no hit at 150 bits.",
     "No change in the text. With the 21,958-genome file the shares are Saccharomycetes 93.8% and Pichiomycetes 82.5% (rounded: 94% and 82%), and 1,274 genomes have no hit at 150 bits (MEASURED, `placed_vs_hits_new/by_class.tsv`). The figure was not redrawn; its `ggpp_synthase` column still shows the 21,933-genome file. This block is for the record only: do not apply it."))

# ---------------- section 6f ----------------
add("Section 6f, Figure 15 caption and table (placement file with 21,958 genomes)",
    ("keeps almost every genome that has a 150-bit hit (21,933 of 22,102)", "keeps almost every genome that has a 150-bit hit (21,958 of 22,102)"),
    ("| All | 15,919 (68.1%) | 22,102 (94.5%) | 21,933 (93.8%) |", "| All | 15,919 (68.1%) | 22,102 (94.5%) | 21,958 (93.9%) |"),
    ("| Saccharomycetes (2,560) | 3.4% | 96.7% | 93.8% |", "| Saccharomycetes (2,557) | 3.4% | 96.7% | 93.8% |"),
    ("| Pichiomycetes (2,929) | 0.4% | 82.5% | 82.4% |", "| Pichiomycetes (2,929) | 0.4% | 82.5% | 82.5% |"),
    ("| Agaricomycetes (1,844) | 67.1% | 91.3% | 91.1% |", "| Agaricomycetes (1,844) | 67.1% | 91.3% | 91.3% |"))
add("Section 6f, score-band table",
    ("| 150 to 200 | 1,979 | 2,558 | 907 |\n| 200 to 250 | 1,577 | 7,234 | 1,419 |\n| 250 to 300 | 2,746 | 5,617 | 3,413 |\n| 300 to 369.3 | 2,060 | 17 | 28 |\n| 369.3 to 450 | 7,966 | 5 | 3 |\n| 450 or more | 14,915 | 13 | 22 |",
     "| 150 to 200 | 1,982 | 2,556 | 906 |\n| 200 to 250 | 1,581 | 7,236 | 1,413 |\n| 250 to 300 | 2,748 | 5,617 | 3,411 |\n| 300 to 369.3 | 2,065 | 17 | 23 |\n| 369.3 to 450 | 7,971 | 3 | 0 |\n| 450 or more | 14,949 | 1 | 0 |"))
add("Section 6f, bullets",
    ("The placement of all 52,479 candidates at 150 bits shows otherwise: 15,444 (29%) fall in the farnesyl synthase clade, with a median score of 243 bits.",
     "The placement of all 52,479 candidates at 150 bits shows otherwise: 15,430 (29%) fall in the farnesyl synthase clade, with a median score of 243 bits."),
    ("Between 150 and 300 bits only 15 to 36% are (6,302 of 28,094 in the band); the rest are on the farnesyl side (15,409) or unassigned (5,739).",
     "Between 150 and 300 bits only 15 to 36% are (6,311 of 27,450 in the band); the rest are on the farnesyl side (15,409) or unassigned (5,730). The old total \"28,094\" was wrong: the three bands of the old table add to 27,450 (6,302 + 15,409 + 5,739)."),
    ("169 genomes have a 150-bit hit and no protein in the clade (74 Saccharomycetes, 40 Sordariomycetes, 11 Lecanoromycetes, 9 Mucoromycetes). Most genomes with a farnesyl-side hit also have a target protein (6,679 of 6,818).",
     "144 genomes have a 150-bit hit and no protein in the clade (74 Saccharomycetes, 38 Sordariomycetes, 11 Lecanoromycetes, 8 Dipodascomycetes, 5 Eurotiomycetes, 8 in other classes). Most genomes with a farnesyl-side hit also have a target protein (6,678 of 6,807)."),
    ("14,659 of the 15,444 (95%) come from Sordariomycetes, Eurotiomycetes and Dothideomycetes.",
     "14,657 of the 15,430 (95%) come from Sordariomycetes, Eurotiomycetes and Dothideomycetes."))

# ---------------- section 6g ----------------
add("Section 6g, first paragraph and the Figure 10 caption",
    ("The five-step record is `results/gainloss/carotenoid_noMicro_blasto_5steps/RUN.md`; the four-step folder `carotenoid_noMicro_blasto/` is unchanged.",
     "The five-step record is `results/gainloss/carotenoid_noMicro_blasto_5steps_v2/RUN.md` (the run of 2026-11-23, `carotenoid_noMicro_blasto_5steps/`, is unchanged); the four-step folder `carotenoid_noMicro_blasto/` is unchanged."),
    ("(ARD for the four carotenoid steps, ER for `ggpp_synthase` by 0.4 AIC units)", "(ARD for the four carotenoid steps, ER for `ggpp_synthase` by 0.5 AIC units)"),
    ("For `ggpp_synthase` the figure shows 0 gains and 60 losses under both models, which is what a step present in 96% of tips gives.**",
     "For `ggpp_synthase` the figure shows 0 gains and 58 losses under both models, which is what a step present in 96% of tips gives.**"))
add("Section 6g, count table and its caption",
    ("| `ggpp_synthase` (ER) | 1,540 / 69 | 0 | 60 | 0 | 0 / 0 | 57 / 3 |", "| `ggpp_synthase` (ER) | 1,542 / 67 | 0 | 58 | 0 | 0 / 0 | 55 / 3 |"),
    ("(`results/gainloss/carotenoid_noMicro_blasto_5steps/gainloss_counts.tsv`)", "(`results/gainloss/carotenoid_noMicro_blasto_5steps_v2/gainloss_counts.tsv`)"),
    ("For `ggpp_synthase`, ER is better by 0.4 AIC units, so the two models are not distinguished, and both give 0 gains and 60 losses. The ARD gain rate of `ggpp_synthase` is 0 (at the boundary), and the loss rate is 0.164 under ARD and 0.167 under ER. The four carotenoid rows equal the four-step run.",
     "For `ggpp_synthase`, ER is better by 0.5 AIC units, so the two models are not distinguished, and both give 0 gains and 58 losses. The ARD gain rate of `ggpp_synthase` is 0 (4e-8, at the boundary), and the loss rate is 0.158 under ARD and 0.158 under ER. The four carotenoid rows equal the four-step run and the earlier five-step run in every integer column."))
add("Section 6g, `ggpp_synthase` paragraph and bullets",
    ("**`ggpp_synthase` is present in 1,540 of 1,609 tips (96%), so it carries little information on gains.**", "**`ggpp_synthase` is present in 1,542 of 1,609 tips (96%), so it carries little information on gains.**"),
    ("The 60 loss branches are 57 tip edges and 3 internal edges.", "The 58 loss branches are 55 tip edges and 3 internal edges."),
    ("Parsimony gives 60 changes and 0 or 1 gain.", "Parsimony gives 58 changes and 0 or 1 gain."),
    ("69 of 1,609. Agaricomycetes 23 of 318, Pichiomycetes 16 of 66 (24%), Lecanoromycetes 4 of 164, Chytridiomycetes 3 of 35. 57 of the 69 are single tips surrounded by present tips.",
     "67 of 1,609. Agaricomycetes 22 of 318, Pichiomycetes 16 of 66 (24%), Lecanoromycetes 4 of 164, Chytridiomycetes 3 of 35. 55 of the 67 are single tips surrounded by present tips."),
    ("1,443 genomes have no placed protein. Pichiomycetes 516 of 2,929 (17.6%), Agaricomycetes 165 of 1,844 (8.9%), Saccharomycetes 159 of 2,560 (6.2%), no class label 140 of 177 (79%).",
     "1,418 genomes have no placed protein. Pichiomycetes 513 of 2,929 (17.5%), Agaricomycetes 161 of 1,844 (8.7%), Saccharomycetes 159 of 2,557 (6.2%), no class label 140 of 183 (77%; 6 of the 183 are the new locustags of the 6 swapped genomes, see the top callout)."),
    ("**Reading trap: 1,443 here and 1,274 in section 6f are both correct.** 1,274 genomes have no hit at 150 bits. 169 more have a candidate but no protein placed in the GGPP synthase clade. 1,274 + 169 = 1,443.",
     "**Reading trap: 1,418 here and 1,274 in section 6f are both correct.** 1,274 genomes have no hit at 150 bits. 144 more have a candidate but no protein placed in the GGPP synthase clade. 1,274 + 144 = 1,418."))
add("Section 6g, Figure 11 caption, co-event table and the sentence under it",
    ("(co-loss q 0.28 to 1.0, no co-gain because it has no gain)", "(co-loss q 0.25 to 1.0, no co-gain because it has no gain)"),
    ("| synthase and `ggpp_synthase` | 0 (no gain in `ggpp_synthase`) | 4 (q 0.28) |\n| desaturase and `ggpp_synthase` | 0 | 4 (q 0.46) |\n| cyclase and `ggpp_synthase` | 0 | 3 (q 0.75) |",
     "| synthase and `ggpp_synthase` | 0 (no gain in `ggpp_synthase`) | 4 (q 0.25) |\n| desaturase and `ggpp_synthase` | 0 | 3 (q 0.79) |\n| cyclase and `ggpp_synthase` | 0 | 3 (q 0.76) |"),
    ("(single genome tips in Lecanoromycetes, Pezizomycetes, Pneumocystomycetes, Agaricomycetes and Sordariomycetes)", "(single genome tips in Lecanoromycetes, Pezizomycetes, Pneumocystomycetes and Agaricomycetes)"))
add("Section 6g, Pagel bullet (Pagel was not re-run; owner decision 2026-11-30)",
    ("**One Pagel test was run for `ggpp_synthase`: `phytoene_synthase` and `ggpp_synthase`, 1,609 tips,",
     "**One Pagel test was run for `ggpp_synthase` on the calls of 2026-11-23 (1,540 present tips; the calls now differ at 2 tips and the test was not repeated, owner decision 2026-11-30): `phytoene_synthase` and `ggpp_synthase`, 1,609 tips,"))

# ---------------- section 6h ----------------
add("Section 6h, record paths and the matched-null reading trap",
    ("The full records are `results/gainloss/carotenoid_noMicro_blasto_5steps/RUN.md` (new primary, five steps), `results/gainloss/carotenoid_noMicro_blasto_5steps_null/` (simulation null) and",
     "The full records are `results/gainloss/carotenoid_noMicro_blasto_5steps_v2/RUN.md` (new primary, five steps, current placement files), `results/gainloss/carotenoid_noMicro_blasto_5steps_v2_null/` (simulation null) and"),
    ("so the matched null's present-tip mean is 1,464 against 1,540 observed** (2.7 gains and 53 losses against 0 and 60 observed; `null_step_diagnostics.tsv`).",
     "so the matched null's present-tip mean is 1,470 against 1,542 observed** (2.5 gains and 51 losses against 0 and 58 observed; `null_step_diagnostics.tsv`)."),
    ("With a stationary root the simulated steps have a mean of 28 to 179 present tips for the four carotenoid steps and 786 for `ggpp_synthase`, against 217 to 737 and 1,540 observed.",
     "With a stationary root the simulated steps have a mean of 28 to 179 present tips for the four carotenoid steps and 786 for `ggpp_synthase`, against 217 to 737 and 1,542 observed. (The as-specified null was not re-run on the 1,542-present calls; these means are from the run of 2026-11-23 and are not expected to move by more than a few tips, UNVERIFIED.)"))
add("Section 6h, null table",
    ("| synthase and desaturase, co-loss | 62 (13) | 8.7 (1.2) | 0.0005 |", "| synthase and desaturase, co-loss | 62 (13) | 8.8 (1.2) | 0.0005 |"),
    ("| desaturase and cyclase, co-loss | 69 (13) | 9.6 (1.3) | 0.0005 |", "| desaturase and cyclase, co-loss | 69 (13) | 9.7 (1.3) | 0.0005 |"),
    ("| synthase and cyclase, co-gain (fused gene) | 9 (1) | 0.20 (0.05) | 0.0005 (internal 0.045, q 0.30) |", "| synthase and cyclase, co-gain (fused gene) | 9 (1) | 0.19 (0.05) | 0.0005 (internal 0.044, q 0.29) |"),
    ("| desaturase and cyclase, co-gain | 8 (1) | 0.17 (0.03) | 0.0005 (internal 0.033, q 0.27) |", "| desaturase and cyclase, co-gain | 8 (1) | 0.17 (0.03) | 0.0005 (internal 0.033, q 0.26) |"),
    ("| `cart` pairs, co-loss | 3 to 6 (0) | 2.6 to 3.4 (0.35 to 0.47) | 0.23 to 0.50 |", "| `cart` pairs, co-loss | 3 to 6 (0) | 2.6 to 3.3 (0.35 to 0.46) | 0.23 to 0.50 |"),
    ("| `ggpp_synthase` with synthase, desaturase, cyclase, co-loss | 4, 4, 3 (0) | 3.5, 4.0, 3.8 (0.39, 0.45, 0.42) | 0.44, 0.55, 0.68 |", "| `ggpp_synthase` with synthase, desaturase, cyclase, co-loss | 4, 3, 3 (0) | 3.3, 3.8, 3.6 (0.38, 0.43, 0.40) | 0.41, 0.70, 0.66 |"),
    ("| `ggpp_synthase` with `cart`, co-loss | 0 (0) | 1.65 (0.19) | 1.0 |", "| `ggpp_synthase` with `cart`, co-loss | 0 (0) | 1.60 (0.19) | 1.0 |"),
    ("(`results/gainloss/carotenoid_noMicro_blasto_5steps_null/null_summary.tsv`, variant `stationary_match0.1`)", "(`results/gainloss/carotenoid_noMicro_blasto_5steps_v2_null/null_summary.tsv`, variant `stationary_match0.1`)"),
    ("The upper limit of the null's 95% interval is 17 to 19 for the core co-loss on all edges and 4 on internal edges, and 8 to 9 for the `ggpp_synthase` co-loss with the core steps.",
     "The upper limit of the null's 95% interval is 17 to 19 for the core co-loss on all edges and 4 on internal edges, and 8 to 9 for the `ggpp_synthase` co-loss with the core steps (unchanged)."))
add("Section 6h, bullets",
    ("the single internal branch for each cyclase pair is within chance after correction (q 0.27 to 0.30)", "the single internal branch for each cyclase pair is within chance after correction (q 0.26 to 0.29)"),
    ("It has 0 gains and 60 losses (section 6g). Its co-loss with synthase, desaturase and cyclase is 4, 4 and 3 branches against a matched-null mean of 3.5, 4.0 and 3.8 (p 0.44, 0.55, 0.68), and 0 with `cart` against 1.65 (p 1.0).",
     "It has 0 gains and 58 losses (section 6g). Its co-loss with synthase, desaturase and cyclase is 4, 3 and 3 branches against a matched-null mean of 3.3, 3.8 and 3.6 (p 0.41, 0.70, 0.66), and 0 with `cart` against 1.60 (p 1.0)."),
    ("The as-specified null gives p 0.028 to 0.048 (q 0.098 to 0.15) for the three core pairs, and that null is misspecified for this step (786 present tips against 1,540 observed).",
     "The as-specified null of 2026-11-23 (not re-run on the current calls) gave p 0.028 to 0.048 (q 0.098 to 0.15) for the three core pairs, and that null is misspecified for this step (786 present tips against 1,540 observed)."),
    ("because 57 of its 60 losses are single tip edges", "because 55 of its 58 losses are single tip edges"))

# ---------------- sections 8 and 9 ----------------
add("Section 9, file table and build command",
    ("| Five-step gain/loss | `results/gainloss/carotenoid_noMicro_blasto_5steps/` (`RUN.md`, `gainloss_counts.tsv`, `co_events.tsv`, `ggpp_synthase_absent_*.tsv`, `pagel/`), null `results/gainloss/carotenoid_noMicro_blasto_5steps_null/`;",
     "| Five-step gain/loss | `results/gainloss/carotenoid_noMicro_blasto_5steps_v2/` (`RUN.md`, `gainloss_counts.tsv`, `co_events.tsv`, `ggpp_synthase_absent_*.tsv`, `compare_vs_5steps.*`; no Pagel), null `results/gainloss/carotenoid_noMicro_blasto_5steps_v2_null/` (run of 2026-11-23: `carotenoid_noMicro_blasto_5steps/` with `pagel/`, null `..._5steps_null/`);"),
    ("  --placed ggpp_synthase=$R/step5/carotenoid/ggpp_synthase/assigned.PROVISIONAL.tsv \\\n  --placed phytoene_synthase=$R/step5/carotenoid/phytoene_synthase_v2/assigned.PROVISIONAL.tsv \\\n  --placed lycopene_cyclase=$R/step5/carotenoid/lycopene_cyclase_v2/assigned.PROVISIONAL.tsv \\\n  --placed phytoene_desaturase=$R/step5/carotenoid/phytoene_desaturase/assigned.PROVISIONAL.tsv \\",
     "  --placed ggpp_synthase=$R/step5/pigment_v2/ggpp_synthase/oldtree/assigned.PROVISIONAL.tsv \\\n  --placed phytoene_synthase=$R/step5/epa999/carotenoid/phytoene_synthase_v2/assigned.PROVISIONAL.tsv \\\n  --placed lycopene_cyclase=$R/step5/epa999/carotenoid/lycopene_cyclase_v2/assigned.PROVISIONAL.tsv \\\n  --placed phytoene_desaturase=$R/step5/epa999/carotenoid/phytoene_desaturase/assigned.PROVISIONAL.tsv \\"))

# ---------------- check and write ----------------
bad = 0
for sec, pairs in B:
    for old, new in pairs:
        n = rep.count(old)
        if n != 1:
            bad += 1
            print("OLD TEXT COUNT", n, "in block:", sec, "|", old[:90], file=sys.stderr)
if bad:
    sys.exit(f"{bad} old texts not found exactly once")

out = []
for i, (sec, pairs) in enumerate(B, 1):
    out.append(f"### Block {i}. {sec}\n\n| Old (current REPORT.md, occurs once) | New |\n|---|---|")
    for old, new in pairs:
        out.append("| " + old.replace("\n", "<br>").replace("|", "\\|") + " | " + new.replace("\n", "<br>").replace("|", "\\|") + " |")
    out.append("")
open(OUT + ".blocks", "w").write("\n".join(out))
print(len(B), "blocks,", sum(len(p) for _, p in B), "pairs; all old texts found once; numbers checked")
