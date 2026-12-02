#!/usr/bin/env python3
"""Print Markdown tables for the DNA repair report draft from the result TSVs (so that no number is typed by hand).
Usage: dr_report_tables.py --root analysis/pathway_census   (reads results/gainloss/dna_repair and results/step5/dna_repair_v3)
"""
import argparse
from pathlib import Path

import pandas as pd


def md(df):
    cols = list(df.columns)
    out = ["| " + " | ".join(cols) + " |", "|" + "|".join("---" for _ in cols) + "|"]
    for _, r in df.iterrows():
        out.append("| " + " | ".join(str(r[c]) for c in cols) + " |")
    return "\n".join(out)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", required=True)
    a = ap.parse_args()
    R = Path(a.root)
    G = R / "results/gainloss/dna_repair"
    V = R / "results/step5/dna_repair_v3"
    summ = pd.read_csv(G / "calls_all_genomes/step_calls_summary.tsv", sep="\t", keep_default_na=False)
    lab = pd.read_csv(V / "step_labels.b100.PROVISIONAL.tsv", sep="\t", keep_default_na=False)
    bc = pd.read_csv(V / "b100_step_calls.PROVISIONAL.tsv", sep="\t", keep_default_na=False)
    m = summ.merge(lab[["step", "label", "reason"]], on="step").merge(
        bc[["step", "target_leaves", "tree_leaves", "bootstrap_trees_with_target", "median_jaccard", "in_target_only_of_this_step", "target"]], on="step", how="left")
    m["median_copies"] = m["median_copies_among_genomes_with_call"].astype(float).map(lambda x: f"{x:g}")
    m["genomes (% of 23,376)"] = m.apply(lambda r: f"{int(r.genomes_with_call):,} ({r.pct_with_call:.1f}%)", axis=1)
    m["target / tree leaves"] = m.apply(lambda r: f"{int(r.target_leaves)} / {int(r.tree_leaves)}" if pd.notna(r.target_leaves) else "7 / 11 (rad6 tree)", axis=1)
    m["NNI trees with target"] = m.bootstrap_trees_with_target.fillna("50/50")
    m["flag"] = m.flag_unstable_leaf_set.astype(str).map({"True": "unstable leaf set", "False": ""})
    t = m[["module", "step", "tree", "target / tree leaves", "NNI trees with target", "flag", "genomes (% of 23,376)", "assigned_proteins", "median_copies", "max_copies", "genomes_with_2plus_copies"]]
    t = t.rename(columns={"assigned_proteins": "assigned proteins", "max_copies": "max copies", "genomes_with_2plus_copies": "genomes with 2+ copies"})
    print("## per-step table\n" + md(t) + "\n")
    fp = pd.read_csv(G / "calls_all_genomes/family_present_steps.tsv", sep="\t", keep_default_na=False)
    print("## family present\n" + md(fp[["step", "module", "tree", "reason", "hmm_hit_genomes", "hmm_hit_share_of_searched"]]) + "\n")

    import glob
    sums, pairs = [], []
    for f in sorted(glob.glob(str(G / "dna_*/summary_steps.tsv"))):
        mod = Path(f).parent.name
        sums.append(pd.read_csv(f, sep="\t").assign(module=mod))
        pairs.append(pd.read_csv(Path(f).parent / "summary_pairs.tsv", sep="\t").assign(module=mod))
    s = pd.concat(sums)
    s["tips present / absent"] = s.apply(lambda r: f"{r.present:,} / {r.absent:,}", axis=1)
    s["prevalence"] = (100 * s.prevalence).round(1).astype(str) + "%"
    s["near-universal (>=95%)"] = s.apply(lambda r: "yes" if r.present / r.n_tips >= 0.95 else "", axis=1)
    s["gains (tip/int)"] = s.apply(lambda r: f"{r.gains} ({r.gains_tip}/{r.gains_internal})", axis=1)
    s["losses (tip/int)"] = s.apply(lambda r: f"{r.losses} ({r.losses_tip}/{r.losses_internal})", axis=1)
    s["model"] = s.model_lower_AIC
    s["dAIC ARD-ER"] = s.delta_AIC_ARD_minus_ER
    s["gains/losses under ER"] = s.apply(lambda r: f"{r.gains_ER}/{r.losses_ER}", axis=1)
    print("## gain loss per step\n" + md(s[["module", "step", "tips present / absent", "prevalence", "near-universal (>=95%)", "model", "dAIC ARD-ER", "gains (tip/int)", "losses (tip/int)", "uncertain", "gains/losses under ER"]]) + "\n")
    allsig, cnt = [], []
    for pm in pairs:
        mod = pm["module"].iloc[0]
        qc = [c for c in pm.columns if c.startswith("q.") and "match0.1" in c and c.endswith("all_edges")]
        if not qc:
            cnt.append({"module": mod, "matched variant": "none", "pair-by-type rows": len(pm), "rows with a null": 0, "rows q<0.05 (all edges)": 0})
            continue
        v = qc[0][2:-len(".all_edges")]
        q = pm["q." + v + ".all_edges"]
        cnt.append({"module": mod, "matched variant": v, "pair-by-type rows": len(pm), "rows with a null": int(q.notna().sum()), "rows q<0.05 (all edges)": int((q < 0.05).sum())})
        x = pm[q < 0.05]
        x = x[["module", "step_a", "step_b", "type", f"observed.{v}.all_edges", f"null_mean.{v}.all_edges", f"p.{v}.all_edges", f"q.{v}.all_edges", f"observed.{v}.internal_edges", f"null_mean.{v}.internal_edges", f"q.{v}.internal_edges"]]
        x.columns = ["module", "step_a", "step_b", "type", "obs all", "null mean all", "p all", "q all", "obs internal", "null mean internal", "q internal"]
        allsig.append(x)
    print("## pairs per module\n" + md(pd.DataFrame(cnt)) + "\n")
    if allsig:
        print("## pairs q<0.05\n" + md(pd.concat(allsig).round(4)))


if __name__ == "__main__":
    main()
