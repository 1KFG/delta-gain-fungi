#!/usr/bin/python3.12
"""Old (50 NNI replicates) against new (100 NNI replicates) for the 4 trees with label-changing steps (PROVISIONAL), and the new step labels file.
Run from analysis/pathway_census after dr_stab100.sh and dr_summary.py (DR_OUT_SUFFIX=b100_ DR_BS_MAP=...).
Outputs in results/step5/dna_repair_v3: bootstrap100_vs_50.PROVISIONAL.tsv, step_labels.b100.PROVISIONAL.tsv (the old step_labels.PROVISIONAL.tsv is kept).
The label rule is unchanged (target needs >= 80% of the replicate trees)."""
import csv, json
R = "results/step5/dna_repair_v3"
TREES = ["snf2", "sf2hel", "chek", "mgmt_atl"]
rd = lambda p: list(csv.DictReader(open(p), delimiter="\t"))
old = {(r["tree"], r["step"]): r for r in rd(f"{R}/step_calls.PROVISIONAL.tsv")}
new = {(r["tree"], r["step"]): r for r in rd(f"{R}/b100_step_calls.PROVISIONAL.tsv")}
rows = []
for T in TREES:
    j50 = json.load(open(f"{R}/{T}/bootstrap_nni/stability.json"))["steps"]
    j100 = json.load(open(f"{R}/{T}/bootstrap_nni100/stability.json"))["steps"]
    # replicates 51-100 alone (new seeds): the count is the difference
    for (t, s), n in new.items():
        if t != T: continue
        o = old[(t, s)]
        a, b = j50.get(s), j100.get(s)
        add = (b["trees_with_target"] - a["trees_with_target"]) if a and b else ""
        rows.append([T, s, o["bootstrap_trees_with_target"], f'{a["fraction_with_target"]:.2f}' if a else "", add if add == "" else f"{add}/50",
                     n["bootstrap_trees_with_target"], f'{b["fraction_with_target"]:.2f}' if b else "", o["label"], n["label"],
                     "CHANGED" if o["label"] != n["label"] or o["flag_unstable_leaf_set"] != n["flag_unstable_leaf_set"] else "same",
                     o["median_jaccard"], n["median_jaccard"], o["target_edge_tbe"], n["target_edge_tbe"], n["reason"]])
hdr = ["tree", "step", "trees_with_target_50", "fraction_50", "added_50_with_target", "trees_with_target_100", "fraction_100", "label_50", "label_100", "label_change",
       "median_jaccard_50", "median_jaccard_100", "tbe_50", "tbe_100", "reason_100"]
with open(f"{R}/bootstrap100_vs_50.PROVISIONAL.tsv", "w") as fo:
    fo.write("\t".join(hdr) + "\n")
    for r in rows: fo.write("\t".join(map(str, r)) + "\n")
NOUSABLE = "no usable decoys under the accepted rule (>=10 bits, >=0.5 HMM coverage, min 2)"
# the 14 steps of the 2026-11-28 UniProt decoy note without enough alignable decoys
FOURTEEN = "apex2 endo4 tdp1 uvde rad18 rad1 rad17 rpa1 topbp1 xpc rad23 rad7_ggr mre11 rad50".split()
lab = rd(f"{R}/step_labels.PROVISIONAL.tsv")
with open(f"{R}/step_labels.b100.PROVISIONAL.tsv", "w") as fo:
    fo.write("\t".join(lab[0].keys()) + "\n")
    for r in lab:
        n = new.get((r["tree"], r["step"]))
        if r["tree"] in TREES and n:
            r["label"], r["flag_unstable_leaf_set"], r["reason"] = n["label"], n["flag_unstable_leaf_set"], n["reason"]
            r["treatment"] = "rebuilt tree with sibling references; 100 NNI replicates"
        if r["step"] in FOURTEEN:
            r["reason"] = NOUSABLE
        fo.write("\t".join(r.values()) + "\n")
print(open(f"{R}/bootstrap100_vs_50.PROVISIONAL.tsv").read())
