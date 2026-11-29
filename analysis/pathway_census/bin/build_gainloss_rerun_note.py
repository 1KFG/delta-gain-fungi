#!/usr/bin/env python3
"""Build the note with old and new report sentences for the four-step carotenoid gain/loss re-run.

Usage: build_gainloss_rerun_note.py [null_summary.tsv] [out.md]
Every old string is copied from reports/carotenoid/REPORT.md and asserted to occur exactly once.
Every new number is read from results/gainloss/carotenoid_noMicro_blasto_4steps_v2/ (and, for comparison,
from the old runs in the wt_realdata worktree, read only).
"""
import csv
import sys

WT = "/bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi_wt_pigment"
RD_ = "/bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi_wt_realdata/analysis/pathway_census/results/gainloss"
PC = WT + "/analysis/pathway_census"
REP = PC + "/reports/carotenoid/REPORT.md"
V2 = PC + "/results/gainloss/carotenoid_noMicro_blasto_4steps_v2"
NULLF = sys.argv[1] if len(sys.argv) > 1 else V2 + "/null/null_summary.tsv"
OUT = sys.argv[2] if len(sys.argv) > 2 else WT + "/docs/superpowers/notes/2026-11-29-carotenoid-gainloss-rerun.md"
text = open(REP).read()
lines = text.split("\n")


def rd(p):
    return list(csv.DictReader(open(p), delimiter="\t"))


def nullmap(p):
    return {(r["step_a"], r["step_b"], r["type"], r["scope"]): r for r in rd(p) if r["variant"] == "stationary_match0.1"}


GC = [r for r in rd(V2 + "/gainloss_counts.tsv") if r["root"] == "Blastocladiomycota" and r["best_by_AIC"] == "1"]
CO = {(r["step_a"], r["step_b"], r["event_a"]): r for r in rd(V2 + "/co_events.tsv")
      if r["root"] == "Blastocladiomycota" and r["event_a"] == r["event_b"]}
EE = rd(V2 + "/edge_events_primary.tsv")
STEPS = ["phytoene_synthase", "phytoene_desaturase", "lycopene_cyclase", "cart"]
S_, D_, L_, C_ = STEPS
NT = 1613
NS = nullmap(NULLF)
OLDN = nullmap(RD_ + "/carotenoid_noMicro_blasto_null/null_summary.tsv")
OLD5 = nullmap(RD_ + "/carotenoid_noMicro_blasto_5steps_null/null_summary.tsv")


def nv(a, b, t, s):
    return NS[(a, b, t, s)]


def ti(step, ev):
    return (sum(1 for r in EE if r[step + "_event"] == ev and int(r["child"]) <= NT),
            sum(1 for r in EE if r[step + "_event"] == ev and int(r["child"]) > NT))


def coti(a, b, ev):
    n = [r for r in EE if r[a + "_event"] == ev and r[b + "_event"] == ev]
    return len(n), sum(int(r["child"]) <= NT for r in n), sum(int(r["child"]) > NT for r in n)


def fm(n):
    return f"{int(n):,}"


def pf(x):
    return f"{float(x):.4g}"


cnt = {r["step"]: r for r in GC}
assert all(cnt[s]["model"] == "ARD" for s in STEPS)
rowtxt = {}
for s in STEPS:
    r = cnt[s]
    gt, gi = ti(s, "gain")
    lt, li = ti(s, "loss")
    assert int(r["gains"]) == gt + gi and int(r["losses"]) == lt + li
    rowtxt[s] = f"| `{s}` | {fm(r['n_present'])} / {fm(r['n_absent'])} | {r['gains']} | {r['losses']} | {r['uncertain']} | {gt} / {gi} | {lt} / {li} |"
dAIC = [abs(float(cnt[s]["delta_AIC_ARD_minus_ER"])) for s in STEPS]
aic_lo, aic_hi = round(min(dAIC)), round(max(dAIC))
core = [(S_, D_), (S_, L_), (D_, L_)]
cartp = [(S_, C_), (D_, C_), (L_, C_)]
cl = [CO[(a, b, "loss")] for a, b in core]
cg = [CO[(a, b, "gain")] for a, b in core]
assert [r["observed"] for r in cl] == ["62", "68", "69"] and [r["observed"] for r in cg] == ["9", "9", "8"]
assert [coti(a, b, "gain")[:2] for a, b in core] == [(9, 7), (9, 8), (8, 7)]
assert [coti(a, b, "loss")[:2] for a, b in core] == [(62, 49), (68, 52), (69, 56)]
for a, b in core + cartp:
    for ev in ("gain", "loss"):
        assert coti(a, b, ev)[0] == int(CO[(a, b, ev)]["observed"])
qdc = float(CO[(D_, C_, "loss")]["q"])
cartq = sorted(float(CO[(a, b, "loss")]["q"]) for a, b in cartp)
means = [float(nv(a, b, "loss_loss", "all_edges")["null_mean"]) for a, b in core]
imeans = [float(nv(a, b, "loss_loss", "internal_edges")["null_mean"]) for a, b in core]
lo_mean, hi_mean, lo_int, hi_int = min(means), max(means), min(imeans), max(imeans)
nhi_all = [float(nv(a, b, "loss_loss", "all_edges")["null_hi"]) for a, b in core]
nhi_int = [float(nv(a, b, "loss_loss", "internal_edges")["null_hi"]) for a, b in core]

items = []


def item(title, old, new):
    for o in old:
        assert text.count(o) == 1, "OLD NOT UNIQUE OR MISSING: " + o[:90]
    ln = text[: text.index(old[0])].count("\n") + 1
    items.append((f"{title} (line {ln})", old, new))


item("Callout: re-check of 2026-11-28",
     ["The heatmaps (section 6d) and the gain and loss figures (sections 6g and 6h) still use the old-tree target, and were not redrawn."],
     ["The heatmaps (section 6d) still use the old-tree target and were not redrawn. The gain and loss analysis (sections 6g and 6h) no longer uses `ggpp_synthase` (owner decision, 2026-11-29). It was re-run with the four carotenoid steps on the current epa-ng placement files, and the gains, losses, models and co-event counts equal the earlier four-step run (`results/gainloss/carotenoid_noMicro_blasto_4steps_v2/RUN.md`)."])

item("Section 1, bullet on the fifth step",
     ["- **A fifth step, `ggpp_synthase`, shares no gains or losses with the other steps beyond chance.** It is present in 1,540 of 1,609 tips with data (96%), with 0 gains and 60 losses. Its co-loss with the three core steps (3 to 4 branches, all tip edges) has p 0.44 to 0.68 against a prevalence-matched null. The core result is unchanged: 62 to 69 shared losses against a null mean of 8 to 10 (section 6h)."],
     [f"- **`ggpp_synthase` is not used in the gain and loss analysis.** It is read as \"family present\" (owner decisions of 2026-11-28 and 2026-11-29), because its placement target is unstable on every tree tested (section 6f and the callout above). It was present in 1,540 of 1,609 tips with data (96%), so it had almost no information on gains (0 gains and 60 losses, 57 of them single tip edges). The earlier five-step run found no co-event with it beyond chance. **The core result of the four-step run:** 62 to 69 shared losses against a prevalence-matched null mean of {lo_mean:.1f} to {hi_mean:.1f} (section 6h). `cart` is within chance."])

item("Section 6g, first paragraph",
     ["Each of the five placed steps is a present or absent call per genus representative: the four carotenoid steps and `ggpp_synthase`, called by placement of hits of 150 bits or more in the GGPP synthase clade (section 6f).",
      "Each step is reported under its better model by AIC (ARD for four steps, ER for `ggpp_synthase`).",
      "The five-step record is `results/gainloss/carotenoid_noMicro_blasto_5steps/RUN.md`; the four-step folder `carotenoid_noMicro_blasto/` is unchanged."],
     ["Each of the four placed steps (`phytoene_synthase`, `phytoene_desaturase`, `lycopene_cyclase`, `cart`) is a present or absent call per genus representative, taken from the placement files of the epa-ng 0.999 re-placement (`results/step5/epa999/carotenoid/`). `ggpp_synthase` is not a step of this analysis (it is read as \"family present\"; section 6f).",
      "Each step is reported under its better model by AIC (ARD for all four steps).",
      "The record is `results/gainloss/carotenoid_noMicro_blasto_4steps_v2/RUN.md`. Its counts equal those of the earlier four-step folder `carotenoid_noMicro_blasto/`."])

item("Section 6g, ASTRAL clause",
     [" the Mk likelihood is higher on FastTree for all four carotenoid steps (the ASTRAL comparison was not repeated with `ggpp_synthase`)."],
     [" the Mk likelihood is higher on FastTree for all four carotenoid steps."])

item("Figure 9 title and caption (the figure must be redrawn with four rings; not done in this task)",
     ["![Figure 9. Presence of five steps on the genus tree.]",
      "*Rings from inside: `phytoene_synthase`, `phytoene_desaturase`, `lycopene_cyclase`, `cart`, `ggpp_synthase` (placed, hits of 150 bits or more); blue is present, grey absent, orange no data.",
      "that the first three rings agree closely, and that the fifth ring is nearly all present with absent tips mostly single or in Pichiomycetes and Agaricomycetes; it does not show"],
     ["![Figure 9. Presence of four steps on the genus tree.]",
      "*Rings from inside: `phytoene_synthase`, `phytoene_desaturase`, `lycopene_cyclase`, `cart`; blue is present, grey absent, orange no data.",
      "and that the first three rings agree closely; it does not show"])

item("Figure 10 caption",
     ["\"[lower AIC]\" marks the better model of each step (ARD for the four carotenoid steps, ER for `ggpp_synthase` by 0.4 AIC units).",
      " For `ggpp_synthase` the figure shows 0 gains and 60 losses under both models, which is what a step present in 96% of tips gives.**"],
     ["\"[lower AIC]\" marks the better model of each step (ARD for all four steps).",
      "**"])

old_tab = ("| `phytoene_synthase` | 737 / 872 | 13 | 85 | 77 | 11 / 2 | 65 / 20 |\n| `phytoene_desaturase` | 687 / 922 | 13 | 117 | 64 | 9 / 4 | 94 / 23 |\n"
           "| `lycopene_cyclase` | 683 / 926 | 15 | 103 | 75 | 13 / 2 | 82 / 21 |\n| `cart` | 217 / 1,392 | 5 | 39 | 17 | 4 / 1 | 34 / 5 |\n"
           "| `ggpp_synthase` (ER) | 1,540 / 69 | 0 | 60 | 0 | 0 / 0 | 57 / 3 |")
item("Section 6g count table: the `ggpp_synthase` row is deleted; the four other rows are unchanged",
     [old_tab], ["\n".join(rowtxt[s] for s in STEPS)])

item("Section 6g table caption",
     ["*Better model by AIC per step (ARD for four steps, ER for `ggpp_synthase`), 0.8 rule, Blastocladiomycota root, 1,609 tips with data (`results/gainloss/carotenoid_noMicro_blasto_5steps/gainloss_counts.tsv`). ARD is better than ER for the four carotenoid steps by 53 to 154 AIC units. For `ggpp_synthase`, ER is better by 0.4 AIC units, so the two models are not distinguished, and both give 0 gains and 60 losses. The ARD gain rate of `ggpp_synthase` is 0 (at the boundary), and the loss rate is 0.164 under ARD and 0.167 under ER. The four carotenoid rows equal the four-step run.*"],
     [f"*Better model by AIC per step (ARD for all four steps), 0.8 rule, Blastocladiomycota root, 1,609 tips with data (`results/gainloss/carotenoid_noMicro_blasto_4steps_v2/gainloss_counts.tsv`). ARD is better than ER by {aic_lo} to {aic_hi} AIC units. The rows equal the earlier four-step run: all integer columns are equal, for both roots. The fitted rates differ in the sixth digit or later (`compare_vs_4steps.counts_compare.tsv`).*"])

item("Section 6g, `ggpp_synthase` paragraph",
     ["**`ggpp_synthase` is present in 1,540 of 1,609 tips (96%), so it carries little information on gains.** Of 1,608 internal nodes, 1,599 are called present, 9 absent and 0 uncertain, and the root is called present (probability 0.9998). The 60 loss branches are 57 tip edges and 3 internal edges. The 3 internal edges are clades with every tip absent: 7 Pichiomycetes, 2 Pichiomycetes and 3 Agaricomycetes (`ggpp_synthase_absent_blocks.tsv`). Parsimony gives 60 changes and 0 or 1 gain. **An absent call is not a loss.** A missing placed hit can be a loss, a cutoff problem or a divergent protein (the fission-yeast GGPP synthase scores 22.6 bits on the HMM, section 6e)."],
     ["**Why `ggpp_synthase` is not in this analysis.** Its placement target is unstable on all trees tested (the target clade of the best tree appears in 0 of 50 to 100 bootstrap trees; callout at the top), and the owner decided on 2026-11-29 to read it as \"family present\". It was also uninformative here: it was present in 1,540 of 1,609 tips (96%), with 0 gains and 60 losses, 57 of them on single tip edges. The five-step run that included it stays on disk as a record (`results/gainloss/carotenoid_noMicro_blasto_5steps/`) and is not used for any result of this report. The four carotenoid rows did not change when it was removed."])

ggbul = [l for l in lines if l.startswith("- **Absent tips by class (genus tips") or l.startswith("- **Absent genomes by class (all 23,376")
         or l.startswith("- **Reading trap: 1,443 here")]
assert len(ggbul) == 3
item("Section 6g, three `ggpp_synthase` bullets", ggbul,
     ["(deleted. The absence tables stay in `results/gainloss/carotenoid_noMicro_blasto_5steps/ggpp_synthase_absent_*.tsv`. Section 6f keeps the 1,274 and 1,443 genomes without a call.)"])

item("Figure 11 caption",
     ["the BH q value over 40 tests (10 pairs by 4 event types).",
      "and that `ggpp_synthase` does not (co-loss q 0.28 to 1.0, no co-gain because it has no gain); it does not show that the null is right, because the draw ignores tree structure and the q values of the core pairs sit at the permutation floor (0.0005)."],
     ["the BH q value over 24 tests (6 pairs by 4 event types).",
      f"and that `cart` does not (co-loss q {cartq[0]:.3f} to {cartq[-1]:.2f}, no co-gain); it does not show that the null is right, because the draw ignores tree structure and the q values of the core pairs sit at the permutation floor (0.0004 with 10,000 permutations)."])

item("Section 6g co-event table: the q of the desaturase and `cart` row changes (BH over 24 tests, not 40); the four `ggpp_synthase` rows are deleted",
     ["| desaturase and `cart` | 0 | 6 (q 0.068) |",
      "| synthase and `ggpp_synthase` | 0 (no gain in `ggpp_synthase`) | 4 (q 0.28) |\n| desaturase and `ggpp_synthase` | 0 | 4 (q 0.46) |\n| cyclase and `ggpp_synthase` | 0 | 3 (q 0.75) |\n| `cart` and `ggpp_synthase` | 0 | 0 (q 1.0) |"],
     [f"| desaturase and `cart` | 0 | 6 (q {qdc:.4f}) |", "(four rows deleted)"])

item("Section 6g, sentence under the co-event table",
     [" The `ggpp_synthase` co-losses are 3 to 4 branches, all tip edges (single genome tips in Lecanoromycetes, Pezizomycetes, Pneumocystomycetes, Agaricomycetes and Sordariomycetes), which is what missing data in single genomes would give."],
     ["(deleted)"])

item("Section 6g, Pagel bullet: remove the `ggpp_synthase` Pagel test",
     [" **One Pagel test was run for `ggpp_synthase`: `phytoene_synthase` and `ggpp_synthase`, 1,609 tips, likelihood ratio 21.4 (4 df), p 2.6e-4 (AIC independent 1366.2, dependent 1352.8; 618 s; `pagel/pagel.phytoene_synthase__ggpp_synthase.tsv`).** It is not read as a link. With `ggpp_synthase` present in 96% of tips the dependent model has little to fit, and presence follows clade structure, so a small p is expected for any clustered trait (UNVERIFIED). The test of shared events is the one in section 6h (p 0.44)."],
     ["(deleted)"])

item("Section 6h, first paragraph",
     ["The full records are `results/gainloss/carotenoid_noMicro_blasto_5steps/RUN.md` (new primary, five steps), `results/gainloss/carotenoid_noMicro_blasto_5steps_null/` (simulation null) and"],
     ["The full records are `results/gainloss/carotenoid_noMicro_blasto_4steps_v2/RUN.md` (new primary, four steps; the simulation null is in its `null/` folder) and"])

item("Section 6h, null paragraph",
     [" **The null is model-aware (a change from the four-step null, which used ARD for every step): each step is simulated and refitted under its own AIC-best model, ARD for the four carotenoid steps and ER for `ggpp_synthase`.** The reason is that the ARD gain rate of `ggpp_synthase` is 0, so an ARD simulation cannot produce a gain (`sim_params.tsv`). The four carotenoid steps keep ARD, and the null means for the core pairs equal the four-step run to within 0.1."],
     [" Each step is simulated and refitted under ARD, which is its AIC-best model (`results/gainloss/carotenoid_noMicro_blasto_4steps_v2/null/sim_params.tsv`). This is the method of the earlier four-step null."])

item("Section 6h, reading trap on the as-specified null",
     ["With a stationary root the simulated steps have a mean of 28 to 179 present tips for the four carotenoid steps and 786 for `ggpp_synthase`, against 217 to 737 and 1,540 observed."],
     ["With a stationary root the simulated steps have a mean of 29 to 171 present tips, against 217 to 737 observed. (The as-specified variant was not re-run. These values are from `results/gainloss/carotenoid_noMicro_blasto_null/null_step_diagnostics.tsv`, which used the same calls and tree.)"])

item("Section 6h, matched null: `ggpp_synthase` sentences",
     [" **For `ggpp_synthase` the window allows at most 1,609 present tips, so the matched null's present-tip mean is 1,464 against 1,540 observed** (2.7 gains and 53 losses against 0 and 60 observed; `null_step_diagnostics.tsv`). The `ggpp_synthase` null is therefore not a close match of the observation."],
     ["(deleted)"])

item("Figure 13 caption",
     ["for the 10 pairs of five steps.", "while the `cart` and `ggpp_synthase` pairs lie inside it;"],
     ["for the 6 pairs of four steps.", "while the `cart` pairs lie inside it;"])


def rowc(label, a, b):
    ra, ri = nv(a, b, "loss_loss", "all_edges"), nv(a, b, "loss_loss", "internal_edges")
    return f"| {label} | {ra['observed']} ({ri['observed']}) | {float(ra['null_mean']):.1f} ({float(ri['null_mean']):.1f}) | {pf(ra['p'])} |"


def rowg(label, a, b):
    ra, ri = nv(a, b, "gain_gain", "all_edges"), nv(a, b, "gain_gain", "internal_edges")
    return (f"| {label} | {ra['observed']} ({ri['observed']}) | {float(ra['null_mean']):.2f} ({float(ri['null_mean']):.2f}) | "
            f"{pf(ra['p'])} (internal {pf(ri['p'])}, q {float(ri['q']):.3g}) |")


cartl = [nv(a, b, "loss_loss", "all_edges") for a, b in cartp]
carti = [nv(a, b, "loss_loss", "internal_edges") for a, b in cartp]
cartg = [nv(a, b, "gain_gain", "all_edges") for a, b in cartp]
ol = [int(r["observed"]) for r in cartl]
newtab = ["| Pair and event | Observed all edges (internal) | Null mean all edges (internal) | p |", "|---|---:|---:|---:|",
          rowc("synthase and desaturase, co-loss", S_, D_), rowc("synthase and cyclase, co-loss (fused gene)", S_, L_),
          rowc("desaturase and cyclase, co-loss", D_, L_),
          rowg("synthase and desaturase, co-gain", S_, D_), rowg("synthase and cyclase, co-gain (fused gene)", S_, L_),
          rowg("desaturase and cyclase, co-gain", D_, L_),
          f"| `cart` pairs, co-loss | {min(ol)} to {max(ol)} (0) | {min(float(r['null_mean']) for r in cartl):.1f} to {max(float(r['null_mean']) for r in cartl):.1f} "
          f"({min(float(r['null_mean']) for r in carti):.2f} to {max(float(r['null_mean']) for r in carti):.2f}) | "
          f"{min(float(r['p']) for r in cartl):.2f} to {max(float(r['p']) for r in cartl):.2f} |",
          f"| `cart` pairs, co-gain | 0 (0) | {min(float(r['null_mean']) for r in cartg):.2f} to {max(float(r['null_mean']) for r in cartg):.2f} | "
          f"{min(float(r['p']) for r in cartg):.1f} |"]
a0 = text.index("| Pair and event | Observed all edges")
endmark = "| `ggpp_synthase` pairs, co-gain | 0 (0) | 0.01 to 0.03 | 1.0 |"
oldfull = text[a0: text.index(endmark) + len(endmark)]
item("Section 6h null table: values of the re-run null in `null/null_summary.tsv`; the three `ggpp_synthase` rows are deleted",
     [oldfull], ["\n".join(newtab)])

item("Section 6h table caption",
     ["(`results/gainloss/carotenoid_noMicro_blasto_5steps_null/null_summary.tsv`, variant `stationary_match0.1`). The q values are those of the file. The upper limit of the null's 95% interval is 17 to 19 for the core co-loss on all edges and 4 on internal edges, and 8 to 9 for the `ggpp_synthase` co-loss with the core steps. `ggpp_synthase` has no gain, so a co-gain with it cannot be tested.*"],
     [f"(`results/gainloss/carotenoid_noMicro_blasto_4steps_v2/null/null_summary.tsv`, variant `stationary_match0.1`). The q values are those of the file. The upper limit of the null's 95% interval is {min(nhi_all):.0f} to {max(nhi_all):.0f} for the core co-loss on all edges and {min(nhi_int):.0f} to {max(nhi_int):.0f} on internal edges.*"])

gb = [l for l in lines if l.startswith("- **`ggpp_synthase` shares no events with the other steps beyond chance.** It has 0 gains and 60 losses (section 6g). Its co-loss")]
assert len(gb) == 1
item("Section 6h, `ggpp_synthase` bullet", gb, ["(deleted. Section 6g explains why `ggpp_synthase` is not in the analysis.)"])

cb = [l for l in lines if l.startswith("- **Core co-loss is more than chance on this tree.**")]
assert len(cb) == 1
item("Section 6h, core co-loss bullet: null means re-read from the re-run null", cb,
     [f"- **Core co-loss is more than chance on this tree.** 62 to 69 observed branches against a null mean of {lo_mean:.0f} to {hi_mean:.0f}, and 13 to 16 internal-edge branches against about {lo_int:.1f} to {hi_int:.1f}."])

item("Section 6h, three-run bullet",
     ["Runs A to C have four steps. The five-step run (B with `ggpp_synthase`) leaves the core, `cart` and root results unchanged (co-gain 9, 9, 8; co-loss 62, 68, 69; `cart` pairs within chance)."],
     ["Runs A to C have four steps. A re-run of run B with the current epa-ng 0.999 placement files (`results/gainloss/carotenoid_noMicro_blasto_4steps_v2/`) gives the same counts, models and co-event counts as B (co-gain 9, 9, 8; co-loss 62, 68, 69; `cart` pairs within chance)."])

item("Section 6h, last bullet",
     ["; the BUSCO and ASTRAL runs with `ggpp_synthase` (they have four steps)."],
     ["."])

item("Section 8, not-done bullet",
     ["a test of whether the whole-lineage `ggpp_synthase` absences (Schizosaccharomycetes, Wallemiomycetes) are a cutoff or divergence effect; "],
     ["(clause deleted: `ggpp_synthase` is not in the gain and loss analysis) "])

old534 = [l for l in lines if l.startswith("| Five-step gain/loss |")]
assert len(old534) == 1
new534 = ("| Four-step gain/loss | `results/gainloss/carotenoid_noMicro_blasto_4steps_v2/` (`RUN.md`, `gainloss_counts.tsv`, `co_events.tsv`, `compare_vs_4steps.*`, `null/`); "
          "inputs `results/step5/epa999/carotenoid/<tree>/assigned.PROVISIONAL.tsv`; code `bin/make_calls_table.py`, `bin/drop_phylum_calls.py`, `bin/prune_tree_tips.R`, "
          "`bin/run_gainloss_roots.R`, `bin/run_null_sim.R`, `bin/summarise_null.R`, `bin/compare_4steps_v2.py`, `slurm/gainloss_run_roots.sbatch`, `slurm/gainloss_null.sbatch`; "
          "figures 9, 10, 11, 13 and 13b must be redrawn with four steps (`fig{9,10,11,13}_*_nomicro.R` in `reports/carotenoid/figures/bin/`) |")
item("Section 9, file table (the five-step folder stays on disk as a record)", old534, [new534])

grep_n = [i + 1 for i, l in enumerate(lines) if "ggpp" in l]
W = []
w = W.append
w("""---
title: "Carotenoid gain and loss without ggpp_synthase: re-run on the current placement files"
subtitle: "Branch pathway-census-pigment-replace. PROVISIONAL. Owner approval 2026-11-29."
date: 2026-11-29
---

::: {.callout-important}
## Status and limits

- Labels: MEASURED = computed from files named here. UNVERIFIED = not tested. All results are PROVISIONAL.
- `reports/carotenoid/REPORT.md` was not edited. The new wording in section 6 is for the main session to apply.
- The figures (9, 10, 11, 13, 13b) were not redrawn. They still show five steps. Redraw them with the four-step scripts before the new captions are true.
- The as-specified (stationary, unmatched) null was not re-run. Only the prevalence-matched null (the main reading) was re-run (section 4).
- Pagel (3 core pairs) was not re-run. UNVERIFIED that a re-run gives the earlier numbers; the calls and the tree are identical, so the input is identical.
:::

## 1. What was run

Method: the four-step run `carotenoid_noMicro_blasto` of 2026-11-22, with one change. The four `assigned.PROVISIONAL.tsv` files come from the epa-ng 0.999/10000 re-placement of 2026-11-28 (`results/step5/epa999/carotenoid/`) instead of the files of 2026-11-22 (in `wt_realdata`, `results/step5/carotenoid/`). Tree, root, models, 0.8 rule, 10,000 permutations and seeds are the same. The record is `results/gainloss/carotenoid_noMicro_blasto_4steps_v2/RUN.md`.

Check of the calls pipeline (MEASURED): with the OLD assigned files, `make_calls_table.py` followed by `drop_phylum_calls.py` in this worktree reproduces the old `calls.tsv` byte for byte (`cmp`). The table builder gives the same table as in the old run.

## 2. Placement files: old against current, per step

MEASURED, `results/gainloss/carotenoid_noMicro_blasto_4steps_v2/compare_vs_4steps.assigned_compare.tsv`. Old = file in `wt_realdata` (epa-ng default, 0.99 and 7 placements). New = file in `results/step5/epa999` (0.999 and 10,000). Rows are matched by protein id.

| Step (tree) | Rows old / new | Rows in one file only | Label differences | Rows with another support value | Largest support difference | Assigned rows old / new | Genomes with an assigned row old / new | Genomes in one set only |
|---|---|---|---|---|---|---|---|---|""")
for r in rd(V2 + "/compare_vs_4steps.assigned_compare.tsv"):
    w(f"| `{r['step']}` (`{r['tree']}`) | {int(r['rows_old']):,} / {int(r['rows_new']):,} | {int(r['rows_only_old']) + int(r['rows_only_new'])} | {r['label_diff']} | {int(r['support_diff']):,} | {float(r['max_abs_support_diff']):.3f} | {int(r['assigned_rows_old']):,} / {int(r['assigned_rows_new']):,} | {int(r['genomes_old']):,} / {int(r['genomes_new']):,} | {int(r['genomes_only_old']) + int(r['genomes_only_new'])} |")
w("""
Reading: no step has a different label, step id, fusion flag, row or genome. Only the support value of some rows differs. The calls use only the label `assigned` per genome, so the calls table is identical (`cmp` of `calls.tsv`). This agrees with the note of 2026-11-28: for these trees the target rows, unassigned rows and genome counts did not change (`results/step5/epa999/epa999_summary_all.tsv`, rows `phytoene_synthase_v2`, `phytoene_desaturase`, `lycopene_cyclase_v2`, `cart`).

Not covered (UNVERIFIED): the four carotenoid steps were not re-searched, and their domains were not cut again from the current protein files. They use the old domains with the new epa-ng setting. Only the ggpp, astaxanthin and melanin/mycosporine steps were re-searched on the 58, 58 and 53 changed genomes.

## 3. Result: the same as the earlier four-step run
""")
w(f"""MEASURED, with `cmp` and `compare_vs_4steps.counts_compare.tsv`.

- `calls.tsv`, `dropped_tips.txt`, `tree.noMicrosporidia.nwk` and `tree.rooted.primary.nwk`: identical to the old run. The tree has 1,613 tips; 1,609 have data.
- `co_events.tsv` (both roots, all pairs and event types: observed, expected, permutation mean, p, q): byte-identical to the old file.
- `edge_events_primary.tsv` and `threshold_sensitivity.tsv`: byte-identical.
- `gainloss_counts.tsv`: the count columns (tips, present, absent, gains, losses, uncertain, parsimony counts, edges, best model by AIC) are equal in 16 of 16 rows (2 roots, 4 steps, 2 models). The fitted rates, log-likelihoods and AIC differ in the sixth digit or later (largest relative difference 1.2e-4, an ER rate of `phytoene_desaturase`; this is optimizer noise). The time column differs.
- Model choice: ARD is better than ER by AIC for every step, as before. AIC ER minus AIC ARD: {", ".join(f"{s} {abs(float(cnt[s]['delta_AIC_ARD_minus_ER'])):.1f}" for s in STEPS)}.
- Gains / losses / uncertain branches (ARD, Blastocladiomycota root): {"; ".join(f"{s} {cnt[s]['gains']} / {cnt[s]['losses']} / {cnt[s]['uncertain']}" for s in STEPS)}.
- Co-events (permutation, 10,000 permutations, BH over 24 tests): co-gain 9, 9, 8 and co-loss 62, 68, 69 for the three core pairs; `cart` co-loss 3, 6, 3. The q of the core pairs is 0.0004. Desaturase and `cart` co-loss: p {float(CO[(D_, C_, 'loss')]['p']):.4f}, q {qdc:.4f}.
- Simulation null (prevalence-matched, N = 2,000 in 8 tasks of 250, base seed 20261122 plus 1000 times the task number, as before): re-run; p is equal to the old four-step null in 20 of 24 rows and differs by at most 0.002 in the others (section 4).

**Conclusion: gains, losses, co-event counts, model choice and permutation p and q values are identical to the earlier four-step run. The simulation-null p values are equal in 20 of 24 rows and differ by at most 0.002 in 4 rows (no change in any conclusion). The only input difference is the support value of some placement rows.**
""")
w("## 4. Simulation null: re-run against the old four-step null and the old five-step null\n")
w("Variant `stationary_match0.1`. A cell with three values is: re-run / old four-step null / old five-step null. The seeds are the same as in the old four-step null. The null means and some p values differ slightly (cause UNVERIFIED; the fitted ARD rates differ in the sixth digit or later, which may change the replicates). The observed counts are equal in all rows.\n")
w("| Pair | Type | Scope | Observed | Null mean | p | q |\n|---|---|---|---:|---|---|---|")
nsame = ntot = 0
maxd = 0.0
obs_same = True
for a, b in core + cartp:
    for t in ("gain_gain", "loss_loss"):
        for sc in ("all_edges", "internal_edges"):
            n_, o4, o5 = nv(a, b, t, sc), OLDN[(a, b, t, sc)], OLD5[(a, b, t, sc)]
            ntot += 1
            nsame += float(n_["p"]) == float(o4["p"])
            maxd = max(maxd, abs(float(n_["p"]) - float(o4["p"])))
            obs_same &= n_["observed"] == o4["observed"] == o5["observed"]
            w(f"| {a} x {b} | {t} | {sc} | {n_['observed']} | {float(n_['null_mean']):.3g} / {float(o4['null_mean']):.3g} / {float(o5['null_mean']):.3g} | {float(n_['p']):.4g} / {float(o4['p']):.4g} / {float(o5['p']):.4g} | {float(n_['q']):.3g} / {float(o4['q']):.3g} / {float(o5['q']):.3g} |")
w(f"\nThe re-run p equals the old four-step p exactly in {nsame} of {ntot} rows (6 pairs, gain and loss, all and internal edges). The largest difference in p is {maxd:.4f}. No p crosses 0.05 in either direction, and no core pair changes (all core all-edge and internal loss p stay at the floor 0.0005). Observed counts equal in all rows: {obs_same}. The q values differ between the columns because each q is corrected over the tests of its own file.\n")
w("## 5. Mentions of `ggpp_synthase` in the report\n")
w(f"`grep -n ggpp reports/carotenoid/REPORT.md` finds {len(grep_n)} lines. Lines about gain and loss: 11 (one clause of the callout), 25 (section 1), 359 to 365, 369 to 385, 389, 399 to 404, 411 (section 6g), 417 to 422, 426, 438 to 447, 463, 491 (section 6h), 517, 534 and 573 (sections 8 and 9). The other lines (23, 41, 73, 182, 197, 198, 209 to 288) are about the cutoff, the placement and the heatmaps, not about gain or loss. This note does not change them. Line 573 is a command line of the build of the five-step calls table. It can stay as the record of the five-step run (the main session decides).\n")
w("Numbers of `ggpp_synthase` gain and loss in sections 6g and 6h, all from `results/gainloss/carotenoid_noMicro_blasto_5steps/` and its null folder: present 1,540 and absent 69 of 1,609 tips; 0 gains; 60 losses (57 tip edges, 3 internal); 0 uncertain; 1,599 of 1,608 internal nodes present and 9 absent; root probability 0.9998; ER better by 0.4 AIC; loss rate 0.164 (ARD) and 0.167 (ER); 69 absent genus tips (Agaricomycetes 23 of 318, Pichiomycetes 16 of 66); 1,443 genomes without a placed protein; co-loss with the three core steps 4, 4, 3 (q 0.28, 0.46, 0.75) and with `cart` 0 (q 1.0); matched-null means 3.5, 4.0, 3.8 and 1.65 (p 0.44, 0.55, 0.68 and 1.0); matched-null present-tip mean 1,464 and as-specified 786; Pagel likelihood ratio 21.4, p 2.6e-4; BH correction over 40 tests; 10 pairs of five steps.\n")
w("## 6. Old and new sentences\n")
w("Each old text is copied from the current `reports/carotenoid/REPORT.md`. The build script asserts that each old string occurs exactly once. Each new number is read from the files named in this note by the same script (`analysis/pathway_census/bin/build_gainloss_rerun_note.py`).\n")
esc = lambda s: s.replace("|", "\\|").replace("\n", "<br>")
for k, (title, old, new) in enumerate(items, 1):
    w(f"### 6.{k} {title}\n")
    w("| Old (current REPORT.md) | New |\n|---|---|")
    for j in range(max(len(old), len(new))):
        w(f"| {esc(old[j]) if j < len(old) else ''} | {esc(new[j]) if j < len(new) else ''} |")
    w("")
w("""## 7. Files

- Results: `analysis/pathway_census/results/gainloss/carotenoid_noMicro_blasto_4steps_v2/` (RUN.md, calls, counts, co-events, comparison tables, null).
- Scripts added: `analysis/pathway_census/bin/compare_4steps_v2.py`, `analysis/pathway_census/bin/build_gainloss_rerun_note.py`.

## 8. Not done and unverified

- Figures 9, 10, 11, 13 and 13b were not redrawn.
- The as-specified null, Pagel, and the BUSCO and ASTRAL runs were not repeated.
- The domains of the four carotenoid steps were not cut again from the current protein files (UNVERIFIED effect).
- Whether the five-step folder should stay in the report's file table is the main session's decision. Nothing was deleted.
""")
open(OUT, "w").write("\n".join(W) + "\n")
print("wrote", OUT, len(items), "items")
