#!/usr/bin/env python3.12
"""Per-step table for the KS+KS_C tree and the full-length 0.8 tree, and the differences (PROVISIONAL).
Usage: compare_trees.py KS_DIR FULL_DIR KS_STABILITY.json FULL_STABILITY.json OUT_PREFIX
Label rule: notes/2026-11-29-pks-ks-tree-rules.md section 4 (target if target <= 90% of leaves, best-tree target identical in >= 80% of
bootstrap trees, >= 50% of the step's proteins exclusive; flag unstable_leaf_set if median Jaccard < 0.5).
Genomes = the locustag part of the protein id (no alias mapping), rows = proteins with label 'assigned'."""
import csv
import json
import sys
from pathlib import Path

ks, full, ks_st, full_st, outp = sys.argv[1:6]
ks, full = Path(ks), Path(full)
STEPS = ["thn_synthase", "hexaketide_pks", "heptaketide_pks"]


def assigned(d, s):
    with open(d / f"assigned.{s}.PROVISIONAL.tsv") as fh:
        rows = [l for l in fh if not l.startswith("#")]
    return [r["protein_id"] for r in csv.DictReader(rows, delimiter="\t") if r["label"] == "assigned"]


def exclusive(scores_tsv, s):
    rows = [r for r in csv.DictReader(open(scores_tsv), delimiter="\t") if r["score_" + s]]
    return sum(1 for r in rows if r["n_steps_hit"] == "1") / len(rows), len(rows)


def members(d, s):
    return {r["label"] for r in csv.DictReader(open(d / f"clade_members.{s}.tsv"), delimiter="\t") if r["our_clade"] == "target"}


def roles(d):
    return {r["label"]: r["role"] for r in csv.DictReader(open(d / "clade_members.tsv"), delimiter="\t")}


res = {}
for name, d, st_path, scores in (("ks", ks, ks_st, ks / "cand" / "pks_scores.tsv"),
                                 ("full", full, full_st, Path("results/search/pks_joint/pks_scores.tsv"))):
    cr = json.load(open(d / "clade_report.json"))
    st = json.load(open(st_path))
    n_leaves = cr["n_leaves"]
    out = {}
    for s in STEPS:
        ps = cr["per_step"][s]
        a = assigned(d, s)
        gen = {p.split("_")[0] for p in a}
        ex, nrows = exclusive(scores, s)
        b = st["steps"][s]
        nb = st["n_bootstrap_trees"]
        t = ps.get("target_size")
        exact = b.get("n_exact_same_target")
        # bin/step5_bootstrap.py gives n_exact_same_target for the full tree; ks_stability.py gives the same key
        ok = t is not None and t / n_leaves <= 0.9 and exact is not None and exact / nb >= 0.8 and ex >= 0.5
        jac = b.get("median_jaccard_with_best_target")
        out[s] = {"leaves": n_leaves, "target_leaves": t, "target_share_of_leaves": t / n_leaves if t else None,
                  "rows_in_target": len(a), "genomes_in_target": len(gen), "genomes": gen, "rows": set(a),
                  "bootstrap_trees": nb, "trees_with_any_target": b["trees_with_target"], "best_target_in_trees": exact,
                  "median_jaccard": jac, "exclusive_share": ex, "step_rows": nrows,
                  "label": "target" if ok else "family present",
                  "flag_unstable_leaf_set": bool(ok and jac is not None and jac < 0.5), "target_set": members(d, s)}
    out["_roles"] = roles(d)
    res[name] = out

rows = []
for s in STEPS:
    for name in ("full", "ks"):
        r = res[name][s]
        rows.append([s, name, r["leaves"], r["target_leaves"], f"{r['target_share_of_leaves']:.3f}", r["rows_in_target"], r["genomes_in_target"],
                     f"{r['best_target_in_trees']}/{r['bootstrap_trees']}", f"{r['trees_with_any_target']}/{r['bootstrap_trees']}",
                     r["median_jaccard"], f"{r['exclusive_share']:.3f}", r["label"], "unstable_leaf_set" if r["flag_unstable_leaf_set"] else ""])
with open(outp + ".per_step.tsv", "w") as fo:
    fo.write("step\ttree\tleaves\ttarget_leaves\ttarget_share\trows_in_target\tgenomes_in_target\tbest_target_in_bootstrap_trees\ttrees_with_any_target\tmedian_jaccard\texclusive_share\tlabel\tflag\n")
    for r in rows:
        fo.write("\t".join(map(str, r)) + "\n")
with open(outp + ".change.tsv", "w") as fo:
    fo.write("step\tgenomes_full\tgenomes_ks\tgained_in_ks\tlost_in_ks\tshared\trows_full\trows_ks\trows_gained\trows_lost\ttarget_leaves_shared\ttarget_leaves_full_only\ttarget_leaves_ks_only\n")
    for s in STEPS:
        f, k = res["full"][s], res["ks"][s]
        tf, tk = f["target_set"], k["target_set"]
        fo.write("\t".join(map(str, [s, f["genomes_in_target"], k["genomes_in_target"], len(k["genomes"] - f["genomes"]), len(f["genomes"] - k["genomes"]),
                                     len(k["genomes"] & f["genomes"]), f["rows_in_target"], k["rows_in_target"], len(k["rows"] - f["rows"]),
                                     len(f["rows"] - k["rows"]), len(tf & tk), len(tf - tk), len(tk - tf)])) + "\n")
labelled = [l for l, r in res["full"]["_roles"].items() if r not in ("representative",)]
with open(outp + ".anchors.tsv", "w") as fo:
    fo.write("anchor\trole\tstep\tin_target_full\tin_target_ks\tchanged\n")
    for l in sorted(labelled):
        for s in STEPS:
            a, b = l in res["full"][s]["target_set"], l in res["ks"][s]["target_set"]
            fo.write(f"{l}\t{res['full']['_roles'][l]}\t{s}\t{int(a)}\t{int(b)}\t{int(a != b)}\n")
print(open(outp + ".per_step.tsv").read())
print(open(outp + ".change.tsv").read())
print("anchors changed:", [l.split('\t')[:3] for l in open(outp + ".anchors.tsv").read().splitlines()[1:] if l.endswith("\t1")])
