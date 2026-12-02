#!/usr/bin/env python3.12
"""Target stability over bootstrap trees for a single-step tree (2026-11-28). PROVISIONAL.
usage: stability_single.py --rule v1|multi --best <bestTree> --bs <all.bootstraps> --refs F --decoys F [--outgroup F] [--members-fa F] --out <json>
For the best tree and each bootstrap tree the target is defined with the rule of the tree (v1: smallest side with all refs and no decoy/outgroup; multi: largest side with all refs and no labelled leaf).
Reports: trees with a target, trees whose target equals the best-tree target, Jaccard (min, median) to the best-tree target."""
import argparse, importlib.util, json, statistics, sys
from pathlib import Path
B = Path(__file__).resolve().parents[2] / "bin"
def load(n):
    s = importlib.util.spec_from_file_location(n, B / f"{n}.py"); m = importlib.util.module_from_spec(s); s.loader.exec_module(m); return m
sc = load("step5_single_ref_clades"); sp = sc.sp
ap = argparse.ArgumentParser()
ap.add_argument("--rule", choices=["v1", "multi"], required=True); ap.add_argument("--best", required=True); ap.add_argument("--bs", required=True)
ap.add_argument("--refs", required=True); ap.add_argument("--decoys", required=True); ap.add_argument("--outgroup"); ap.add_argument("--members-fa"); ap.add_argument("--out", required=True)
a = ap.parse_args()
upo = sp.load_upo()
refs = set(sp.ids_in_fasta(a.refs)); decoys = set(sp.ids_in_fasta(a.decoys))
og = set(sp.ids_in_fasta(a.outgroup)) if a.outgroup else set(); mem = set(sp.ids_in_fasta(a.members_fa)) if a.members_fa else set()
def target(nwk):
    top = upo.parse_newick(nwk)
    for i, n in enumerate(sp._nodes(top)[1:]): n.edge = i
    bip = upo.edge_bipartitions(top)
    f = sp.define_clades if a.rule == "v1" else sc.define_single_ref_clades
    return f(bip, refs, decoys, og, mem)["target"]
best = target(open(a.best).read())
res = {"best_target_size": len(best) if best else None}
n = has = same = 0; jac = []
for line in open(a.bs):
    if not line.strip(): continue
    n += 1; t = target(line)
    if t is None: continue
    has += 1; same += (t == best)
    jac.append(len(t & best) / len(t | best))
res.update({"bootstrap_trees": n, "with_target": has, "target_equals_best": same, "jaccard_min": min(jac) if jac else None, "jaccard_median": statistics.median(jac) if jac else None})
json.dump(res, open(a.out, "w"), indent=1); print(res)
