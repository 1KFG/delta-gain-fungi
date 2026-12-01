#!/usr/bin/env python3.12
"""Stability rule for target labels (owner decision 4, 2026-11-27, PROVISIONAL).
A step is `target` when: (a) its target holds at most 90% of the tree leaves, (b) the target exists in at least 80% of the bootstrap trees,
(c) at least 50% of the step's proteins (rows) are exclusive to it (no row of another step of the same tree). Otherwise `family present`.
Flag `unstable_leaf_set` when the median Jaccard index of the replicate targets with the best-tree target is below 0.5; the label is kept.
Usage: label_rule.py <tree label> <run folder> <clade_report.json> <stability.json> <scores.tsv> <steps comma list>  (appends rows to stdout as TSV)"""
import csv, json, sys
label, run, cr, st, scores, steps = sys.argv[1:7]
c = json.load(open(cr)); s = json.load(open(st)); n_leaves = c["n_leaves"]
sc = list(csv.DictReader(open(scores), delimiter="\t"))
for step in steps.split(","):
    rows = [r for r in sc if r["score_" + step]]
    excl = sum(1 for r in rows if r["n_steps_hit"] == "1") / len(rows)
    ps = c["per_step"][step]
    tsize = ps.get("target_size")
    frac = tsize / n_leaves if tsize else None
    b = s["steps"][step]
    exists = b["fraction_with_target"]
    jac = b.get("median_jaccard_with_best_target")
    ok_a = tsize is not None and frac <= 0.9
    ok_b = exists >= 0.8
    ok_c = excl >= 0.5
    lab = "target" if (ok_a and ok_b and ok_c) else "family present"
    flag = "unstable_leaf_set" if (lab == "target" and jac is not None and jac < 0.5) else ""
    why = []
    if not ok_a: why.append("no target in best tree" if tsize is None else f"target {frac:.1%} of leaves (>90%)")
    if not ok_b: why.append(f"target in {exists:.0%} of bootstrap trees (<80%)")
    if not ok_c: why.append(f"exclusive proteins {excl:.1%} (<50%)")
    print("\t".join([step, label, str(tsize or ""), str(n_leaves), f"{frac:.3f}" if frac else "", f"{exists:.2f}", f"{excl:.3f}",
                     "" if jac is None else f"{jac:.2f}", lab, flag, "; ".join(why)]))
