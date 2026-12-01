#!/usr/bin/env python3.12
"""Before/after for the NOX joint tree at 0.7 identity (owner decision 2026-11-28). Before = nox2_joint (0.5), after = nox07_joint (0.7).
Run from analysis/pathway_census. Prints TSV and the stability rule (label_rule.py logic)."""
import csv, json, os
R = "results/step5/ros_metal"; SC = "results/search/nox_joint/nox_scores.tsv"
scr = list(csv.DictReader(open(SC), delimiter="\t"))
def calls(d, s):
    p = f"{d}/assign.{s}.tsv"
    return {r["query"]: r["our_clade"] for r in csv.DictReader(open(p), delimiter="\t")} if os.path.exists(p) else None
def rule(d, step):
    c = json.load(open(f"{d}/clade_report.json")); s = json.load(open(f"{d}/bootstrap_nni/stability.json")); ps = c["per_step"][step]
    rows = [r for r in scr if r["score_" + step]]
    ex = sum(1 for r in rows if r["n_steps_hit"] == "1") / len(rows)
    t = ps.get("target_size"); fr = t / c["n_leaves"] if t else None
    b = s["steps"][step]; jac = b.get("median_jaccard_with_best_target"); fb = b["fraction_with_target"]
    ok = t is not None and fr <= 0.9 and fb >= 0.8 and ex >= 0.5
    return t, c["n_leaves"], fb, jac, ex, ("target" if ok else "family present")
print("step\ttree\trows\ttarget_leaves\ttree_leaves\trows_in_target\tgenomes_in_target\tboot_trees_with_target\tmedian_jaccard\texclusive_share\trule_label")
for step in ("nox_a", "nox_b", "ferric_reductase"):
    rows = [r["protein_id"] for r in scr if r["score_" + step]]
    for tree in ("nox2_joint", "nox07_joint"):
        d = f"{R}/{tree}"; c = calls(d, step)
        tg = [p for p in rows if c and c.get(p) == "target"]
        t, n, fb, jac, ex, lab = rule(d, step)
        print("\t".join(map(str, [step, tree, len(rows), t or "", n, len(tg) if c else "", len({p.split('_')[0] for p in tg}) if c else "", f"{fb:.2f}", "" if jac is None else f"{jac:.2f}", f"{ex:.3f}", lab])))
