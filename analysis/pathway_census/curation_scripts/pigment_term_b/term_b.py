#!/usr/bin/env python3.12
"""Term (b) of the stability rule on the NNI bootstrap trees of a stored tree (2026-11-29). PROVISIONAL.
usage: term_b.py --root <analysis/pathway_census> --group G --step S [--step S2 ...] [--out-dir D]
Reads results/step5/pigment_term_b/<G>/{ref.raxml.bestTree, bootstrap_nni/bs_*.raxml.bootstraps, <S>/clade_members.tsv}.
Roles (reference, decoy, outgroup, named member) come from clade_members.tsv of the step. The clade rule is the one that reproduces the stored
target of the best tree exactly: 'smallest' (step5_place.define_clades: smallest side with all refs, no decoy/outgroup) or 'largest_free'
(step5_single_ref_clades: largest side with all refs and no decoy/outgroup/named member). The outgroups are passed to the rule (as ks_stability.py does).
Per step: best-tree target size, trees with a target, trees whose target equals the best-tree target (term b = that count / all trees), median Jaccard (over trees
with a target, as bin/step5_bootstrap.py) and median Jaccard with a missing target counted as 0."""
import argparse, csv, glob, importlib.util, json, statistics, sys
from pathlib import Path
ap = argparse.ArgumentParser()
ap.add_argument("--root", required=True); ap.add_argument("--group", required=True); ap.add_argument("--step", action="append", required=True)
ap.add_argument("--bs-glob", default="bs_*.raxml.bootstraps"); ap.add_argument("--out-dir")
a = ap.parse_args()
root = Path(a.root); B = root / "bin"
def load(n):
    s = importlib.util.spec_from_file_location(n, B / f"{n}.py"); m = importlib.util.module_from_spec(s); s.loader.exec_module(m); return m
sc = load("step5_single_ref_clades"); sp = sc.sp
upo = sp.load_upo()
G = root / "results/step5/pigment_term_b" / a.group
def bips(nwk):
    top = upo.parse_newick(nwk)
    for i, n in enumerate(sp._nodes(top)[1:]): n.edge = i
    return upo.edge_bipartitions(top)
rules = {"smallest": sp.define_clades, "largest_free": sc.define_single_ref_clades}
best_bip = bips((G / "ref.raxml.bestTree").read_text())
files = sorted(glob.glob(str(G / "bootstrap_nni" / a.bs_glob)))
trees = [l.strip() for f in files for l in open(f) if l.strip()]
bs_bip = [bips(t) for t in trees]
n = len(trees)
out = {"group": a.group, "bootstrap_files": [Path(f).name for f in files], "bootstrap_trees": n, "steps": {}}
for step in a.step:
    rows = list(csv.DictReader(open(G / step / "clade_members.tsv"), delimiter="\t"))
    role = {r["label"]: r["role"] for r in rows}
    refs = {l for l, r in role.items() if r == "reference"}; dec = {l for l, r in role.items() if r == "decoy"}
    og = {l for l, r in role.items() if "outgroup" in r}; mem = {l for l, r in role.items() if r == "named_member"}
    stored = frozenset(r["label"] for r in rows if r["our_clade"] == "target")
    used = None
    for name, f in rules.items():
        t = f(best_bip, refs, dec, og, mem)["target"]
        if t is not None and frozenset(t) == stored: used = name; break
    res = {"leaves": len(role), "refs": len(refs), "decoys": len(dec), "outgroups": len(og), "named_members": len(mem), "stored_target": len(stored), "rule": used}
    if used is None:
        res["error"] = "no rule reproduces the stored best-tree target"; out["steps"][step] = res; continue
    f = rules[used]; bt = frozenset(f(best_bip, refs, dec, og, mem)["target"])
    tg = [f(b, refs, dec, og, mem)["target"] for b in bs_bip]
    has = [frozenset(t) for t in tg if t is not None]
    jac = [len(t & bt) / len(t | bt) for t in has]
    j0 = jac + [0.0] * (n - len(has))
    ex = sum(1 for t in has if t == bt)
    res.update({"best_target": len(bt), "target_share_of_leaves": round(len(bt) / len(role), 4), "trees_with_target": len(has), "trees_exact_target": ex,
                "term_b_fraction": round(ex / n, 4) if n else None, "median_jaccard_trees_with_target": round(statistics.median(jac), 4) if jac else None,
                "median_jaccard_missing_as_0": round(statistics.median(j0), 4) if j0 else None, "jaccard_min": round(min(jac), 4) if jac else None,
                "n_jaccard_ge_0.9": sum(1 for j in jac if j >= 0.9)})
    out["steps"][step] = res
o = Path(a.out_dir) if a.out_dir else G
(o / "term_b.json").write_text(json.dumps(out, indent=1) + "\n")
print(json.dumps(out, indent=1))
