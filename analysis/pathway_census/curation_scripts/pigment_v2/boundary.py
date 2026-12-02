#!/usr/bin/env python3.12
"""Compare the clade files of an old and a rebuilt tree (2026-11-28). PROVISIONAL.
usage: boundary.py <old clade_members.tsv> <new clade_members.tsv> <old clade_report.json> <new clade_report.json>
Prints JSON: leaves, target size, shared leaves, leaves with a changed clade label, and the same for NON-representative leaves only (references, decoys, outgroups, named members: the fixed anchors)."""
import csv, json, sys
from collections import Counter
def rd(p): return {r["label"]: (r["our_clade"], r["role"]) for r in csv.DictReader(open(p), delimiter="\t")}
o, n = rd(sys.argv[1]), rd(sys.argv[2])
ro, rn = json.load(open(sys.argv[3])), json.load(open(sys.argv[4]))
sh = set(o) & set(n)
moved = {k: (o[k][0] or "-", n[k][0] or "-", o[k][1]) for k in sh if o[k][0] != n[k][0]}
anch = {k for k in sh if o[k][1] != "representative"}
am = {k: v for k, v in moved.items() if k in anch}
tg = lambda d: {k for k, v in d.items() if v[0] == "target"}
to, tn = tg(o), tg(n)
anch_o_t = {k for k in to if k in anch}; anch_n_t = {k for k in tn if k in anch}
r = {"leaves_old": len(o), "leaves_new": len(n), "shared_leaves": len(sh), "target_old": len(to), "target_new": len(tn),
     "target_report_old": ro.get("target_size"), "target_report_new": rn.get("target_size"),
     "anchor_leaves_shared": len(anch), "anchor_label_changes": len(am), "anchor_changes": am,
     "anchors_in_target_old": sorted(anch_o_t), "anchors_in_target_new": sorted(anch_n_t),
     "shared_leaf_label_changes_all": len(moved), "label_counts_old": dict(Counter(v[0] or "-" for v in o.values())), "label_counts_new": dict(Counter(v[0] or "-" for v in n.values())),
     "anchors_only_old": sorted(k for k, v in o.items() if v[1] != "representative" and k not in n), "anchors_only_new": sorted(k for k, v in n.items() if v[1] != "representative" and k not in o)}
print(json.dumps(r, indent=1))
