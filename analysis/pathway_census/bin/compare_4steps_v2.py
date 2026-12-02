#!/usr/bin/env python3
"""Compare the 4-step gain/loss re-run (epa-ng 0.999 placements) with the earlier run (carotenoid_noMicro_blasto).

Usage: compare_4steps_v2.py --old-assigned-root <pathway_census of old run> --new-assigned-root <pathway_census with epa999>
         --old-gl <old gainloss dir> --new-gl <new gainloss dir> --out-prefix <path prefix>
Writes <prefix>.assigned_compare.tsv, <prefix>.counts_compare.tsv and prints a summary. Reads plain TSV or .zst/.gz not needed here.
"""
import argparse, csv, sys

STEPS = {"phytoene_synthase": ("phytoene_synthase_v2",), "phytoene_desaturase": ("phytoene_desaturase",),
         "lycopene_cyclase": ("lycopene_cyclase_v2",), "cart": ("cart",)}
INT_COLS = ["model", "n_tips", "n_present", "n_absent", "npar", "gains", "losses", "uncertain", "same", "n_edges",
            "pars_changes", "pars_gains_late", "pars_losses_late", "pars_gains_early", "pars_losses_early", "best_by_AIC"]
FLOAT_COLS = ["logLik", "AIC", "rate_01", "rate_10", "delta_AIC_ARD_minus_ER"]


def rd_assigned(p):
    d = {}
    for l in open(p):
        if l.startswith("#") or l.startswith("protein_id"):
            continue
        f = l.rstrip("\n").split("\t")
        d[f[0]] = f
    return d


def genomes(d):
    return {k.split("_")[0] for k, v in d.items() if v[3] == "assigned"}


def main():
    ap = argparse.ArgumentParser()
    for k in ("old-assigned-root", "new-assigned-root", "old-gl", "new-gl", "out-prefix"):
        ap.add_argument("--" + k, required=True)
    a = ap.parse_args()
    out = []
    for step, (tree,) in STEPS.items():
        o = rd_assigned(f"{a.old_assigned_root}/results/step5/carotenoid/{tree}/assigned.PROVISIONAL.tsv")
        n = rd_assigned(f"{a.new_assigned_root}/results/step5/epa999/carotenoid/{tree}/assigned.PROVISIONAL.tsv")
        common = set(o) & set(n)
        go, gn = genomes(o), genomes(n)
        out.append(dict(step=step, tree=tree, rows_old=len(o), rows_new=len(n), rows_only_old=len(set(o) - set(n)),
                        rows_only_new=len(set(n) - set(o)),
                        label_diff=sum(o[k][3] != n[k][3] for k in common), step_id_diff=sum(o[k][1] != n[k][1] for k in common),
                        fusion_diff=sum(o[k][4] != n[k][4] for k in common), support_diff=sum(o[k][2] != n[k][2] for k in common),
                        max_abs_support_diff=max(abs(float(o[k][2]) - float(n[k][2])) for k in common),
                        assigned_rows_old=sum(v[3] == "assigned" for v in o.values()), assigned_rows_new=sum(v[3] == "assigned" for v in n.values()),
                        genomes_old=len(go), genomes_new=len(gn), genomes_only_old=len(go - gn), genomes_only_new=len(gn - go)))
    cols = list(out[0])
    with open(a.out_prefix + ".assigned_compare.tsv", "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in out:
            fh.write("\t".join(str(r[c]) for c in cols) + "\n")
    ro = list(csv.DictReader(open(a.old_gl + "/gainloss_counts.tsv"), delimiter="\t"))
    rn = list(csv.DictReader(open(a.new_gl + "/gainloss_counts.tsv"), delimiter="\t"))
    assert [(r["root"], r["step"], r["model"]) for r in ro] == [(r["root"], r["step"], r["model"]) for r in rn]
    res = []
    for x, y in zip(ro, rn):
        res.append([x["root"], x["step"], x["model"]] + [int(x[c] == y[c]) for c in INT_COLS if c != "model"] +
                   [f"{max(abs(float(x[c]) - float(y[c])) / max(abs(float(x[c])), 1e-12) for c in FLOAT_COLS):.3g}"])
    hdr = ["root", "step", "model"] + [c + "_equal" for c in INT_COLS if c != "model"] + ["max_rel_diff_float_cols"]
    with open(a.out_prefix + ".counts_compare.tsv", "w") as fh:
        fh.write("\t".join(hdr) + "\n")
        for r in res:
            fh.write("\t".join(map(str, r)) + "\n")
    print("all integer columns equal in", sum(all(v == 1 for v in r[3:-1]) for r in res), "of", len(res), "rows")


main()
