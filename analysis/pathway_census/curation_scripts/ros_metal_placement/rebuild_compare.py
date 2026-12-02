#!/usr/bin/env python3.12
"""Before/after table of the rebuilt trees (owner decision 2026-11-27). Before = the old tree with the fixed extraction (`*_fix`, no-outgroup clades, old bootstrap),
after = the rebuilt tree (`*2_joint`, fixed extraction, NNI bootstrap 100). Writes TSV on stdout."""
import csv, json, os, subprocess, sys
R = "results/step5/ros_metal"
trees = [  # name, old folder, old clade report, old stability, new folder, scores, steps
    ("nox", f"{R}/nox_fix", f"{R}/nox_joint/no_outgroup/clade_report.json", f"{R}/nox_joint/bootstrap/stability_noog.json", f"{R}/nox2_joint", "results/search/nox_joint/nox_scores.tsv", "nox_a,nox_b,ferric_reductase"),
    ("p1b", f"{R}/p1b_fix", f"{R}/p1b_joint/no_outgroup/clade_report.json", f"{R}/p1b_joint/bootstrap/stability_noog.json", f"{R}/p1b2_joint", "results/search/p1b_joint/p1b_scores.tsv", "cu_atpase_p1b,pca1_cd_atpase"),
    ("nrps", f"{R}/nrps_fix", f"{R}/nrps_joint/no_outgroup/clade_report.json", f"{R}/nrps_joint/bootstrap/stability_noog.json", f"{R}/nrps2_joint", "results/search/nrps_joint/nrps_scores.tsv", "nrps_ferrichrome_type,nrps_fusarinine_type,nrps_coprinoferrin_type"),
    ("mco07", f"{R}/mco07_fix", f"{R}/mco07_joint/clade_report.json", f"{R}/mco07_joint/bootstrap_nni/stability.json", f"{R}/mco2_joint", "results/search/mco07_joint/mco_scores.tsv", "ferroxidase_fet3,laccase_abr2,mco_abr1,laccase_diphenol"),
]
def calls(d, s):
    p = f"{d}/assign.{s}.tsv"
    return {r["query"]: r["our_clade"] for r in csv.DictReader(open(p), delimiter="\t")} if os.path.exists(p) else None
def label(cr, st, sc, step):
    c = json.load(open(cr)); s = json.load(open(st)); ps = c["per_step"][step]
    rows = [r for r in csv.DictReader(open(sc), delimiter="\t") if r["score_" + step]]
    ex = sum(1 for r in rows if r["n_steps_hit"] == "1") / len(rows)
    t = ps.get("target_size"); fr = t / c["n_leaves"] if t else None
    b = s["steps"][step]; jac = b.get("median_jaccard_with_best_target")
    ok = t is not None and fr <= 0.9 and b["fraction_with_target"] >= 0.8 and ex >= 0.5
    lab = "target" if ok else "family present"
    flag = " (unstable leaf set)" if ok and jac is not None and jac < 0.5 else ""
    return t, c["n_leaves"], b["fraction_with_target"], jac, lab + flag
print("\t".join(["tree", "step", "rows", "old_target_leaves", "new_target_leaves", "old_rows_in_target", "new_rows_in_target", "old_genomes_in_target", "new_genomes_in_target",
                 "old_boot_target_freq", "new_boot_target_freq(NNI100)", "old_label", "new_label", "label_changes"]))
ONLY = set(os.environ.get("TREES", "nox,p1b,nrps,mco07").split(","))
for name, od, ocr, ost, nd, sc, steps in trees:
    if name not in ONLY: continue
    scr = list(csv.DictReader(open(sc), delimiter="\t"))
    for step in steps.split(","):
        rows = [r["protein_id"] for r in scr if r["score_" + step]]
        res = []
        for d in (od, nd):
            c = calls(d, step)
            if c is None: res += ["", ""]; continue
            tg = [p for p in rows if c.get(p) == "target"]
            res += [str(len(tg)), str(len({p.split('_')[0] for p in tg}))]
        o = label(ocr, ost, sc, step); n = label(f"{nd}/clade_report.json", f"{nd}/bootstrap_nni/stability.json", sc, step)
        chg = "" if o[4].split(" (")[0] == n[4].split(" (")[0] else "CHANGES"
        print("\t".join([name, step, str(len(rows)), str(o[0] or ""), str(n[0] or ""), res[0], res[2], res[1], res[3], f"{o[2]:.2f}", f"{n[2]:.2f}", o[4], n[4], chg]))
