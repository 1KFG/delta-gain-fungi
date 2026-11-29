#!/usr/bin/env python3.12
"""Target stability over bootstrap trees, with rogue leaves and a pruning diagnostic (2026-11-28). PROVISIONAL.
usage: stability_rogue.py --rule v1|multi --best <bestTree> --bs <all.bootstraps> --refs F --decoys F [--outgroup F] [--members-fa F] --out-prefix P [--ks 5,10,20,40]
Writes P.json (metrics for the full leaf set and for pruned sets) and P.rogue.tsv (per leaf: how often it is in the target).
Target rule per tree = the rule of the tree (v1: smallest side with all refs and no decoy/outgroup; multi: largest side with all refs and no labelled leaf).
A rogue leaf = a leaf whose in-target status in a bootstrap tree differs from its status in the best tree, counted over bootstrap trees that have a target.
Pruning is done on the bipartitions (leaf removed from both sides; no new tree search). References are never pruned. The pruned result is a DIAGNOSTIC, not a label."""
import argparse, importlib.util, json, statistics
from pathlib import Path
B = Path(__file__).resolve().parents[2] / "bin"
def load(n):
    s = importlib.util.spec_from_file_location(n, B / f"{n}.py"); m = importlib.util.module_from_spec(s); s.loader.exec_module(m); return m
sc = load("step5_single_ref_clades"); sp = sc.sp
ap = argparse.ArgumentParser()
ap.add_argument("--rule", choices=["v1", "multi"], required=True); ap.add_argument("--best", required=True); ap.add_argument("--bs", required=True)
ap.add_argument("--refs", required=True); ap.add_argument("--decoys", required=True); ap.add_argument("--outgroup"); ap.add_argument("--members-fa")
ap.add_argument("--out-prefix", required=True); ap.add_argument("--ks", default="5,10,20,40")
a = ap.parse_args()
upo = sp.load_upo()
refs = set(sp.ids_in_fasta(a.refs)); decoys = set(sp.ids_in_fasta(a.decoys))
og = set(sp.ids_in_fasta(a.outgroup)) if a.outgroup else set(); mem = set(sp.ids_in_fasta(a.members_fa)) if a.members_fa else set()
f = sp.define_clades if a.rule == "v1" else sc.define_single_ref_clades
def bips(nwk):
    top = upo.parse_newick(nwk)
    for i, n in enumerate(sp._nodes(top)[1:]): n.edge = i
    return list(upo.edge_bipartitions(top).values())
def target(bp, drop=frozenset()):
    d = {}
    for i, (x, y) in enumerate(bp):
        x, y = x - drop, y - drop
        if x and y: d[i] = (x, y)
    return f(d, refs - drop, decoys - drop, og - drop, mem - drop)["target"]
best_bp = bips(open(a.best).read())
bs_bp = [bips(l) for l in open(a.bs) if l.strip()]
leaves = frozenset(best_bp[0][0] | best_bp[0][1])
def metrics(drop):
    bt = target(best_bp, drop)
    r = {"leaves": len(leaves - drop), "pruned": len(drop), "best_target": len(bt) if bt else None,
         "target_fraction_of_leaves": round(len(bt) / len(leaves - drop), 4) if bt else None}
    tg = [target(b, drop) for b in bs_bp]
    has = [t for t in tg if t is not None]
    jac = [len(t & bt) / len(t | bt) for t in has] if bt else []
    r.update({"bootstrap_trees": len(bs_bp), "with_target": len(has), "target_equals_best": sum(1 for t in has if t == bt),
              "fraction_equals_best": round(sum(1 for t in has if t == bt) / len(bs_bp), 4),
              "jaccard_median": round(statistics.median(jac), 4) if jac else None, "jaccard_min": round(min(jac), 4) if jac else None,
              "n_jaccard_ge_0.9": sum(1 for j in jac if j >= 0.9)})
    return r, bt, tg
res = {"full": None}
r0, bt0, tg0 = metrics(frozenset()); res["full"] = r0
# rogue leaves
has0 = [t for t in tg0 if t is not None]
rows = []
for l in leaves:
    inb = l in bt0
    n_in = sum(1 for t in has0 if l in t)
    sw = (len(has0) - n_in) if inb else n_in
    role = "reference" if l in refs else "decoy" if l in decoys else "outgroup" if l in og else "named_member" if l in mem else "representative"
    rows.append((l, role, "target" if inb else "other", n_in, len(has0), sw, sw / len(has0) if has0 else 0))
rows.sort(key=lambda x: (-x[5], x[0]))
with open(a.out_prefix + ".rogue.tsv", "w") as fh:
    fh.write("leaf\trole\tbest_tree_side\ttrees_in_target\ttrees_with_target\tswitches\tswitch_fraction\n")
    for r in rows: fh.write("\t".join(str(x) if not isinstance(x, float) else f"{x:.3f}" for x in r) + "\n")
res["n_leaves_switching_ge_0.1"] = sum(1 for r in rows if r[6] >= 0.1); res["n_leaves_switching_ge_0.3"] = sum(1 for r in rows if r[6] >= 0.3)
res["top_rogue"] = [dict(zip(["leaf", "role", "side", "in_target", "n", "switches", "frac"], [r[0], r[1], r[2], r[3], r[4], r[5], round(r[6], 3)])) for r in rows[:20]]
cand = [r[0] for r in rows if r[0] not in refs and r[5] > 0]
res["pruned"] = {}
for k in [int(x) for x in a.ks.split(",") if x]:
    drop = frozenset(cand[:k])
    rk, _, _ = metrics(drop); rk["roles_dropped"] = {ro: sum(1 for r in rows if r[0] in drop and r[1] == ro) for ro in ("representative", "decoy", "named_member", "outgroup")}
    res["pruned"][k] = rk
json.dump(res, open(a.out_prefix + ".json", "w"), indent=1); print(json.dumps({k: v for k, v in res.items() if k != "top_rogue"}, indent=1))
