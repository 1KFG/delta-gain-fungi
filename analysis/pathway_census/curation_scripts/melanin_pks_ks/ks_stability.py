#!/usr/bin/env python3.12
"""Stability of the PKS targets on the KS+KS_C tree, with the outgroup leaves as boundary leaves (PROVISIONAL).

bin/step5_bootstrap.py `stability` passes an empty outgroup set to the target rule. This tree has outgroups, so this script
applies the same rule (step5_joint.define_joint_targets) WITH the outgroups, tree by tree, and also tests the root rule:
HR-PKS leaves form one clade = one bipartition side holds exactly the outgroup leaves.

Usage: ks_stability.py --best-tree T --bs-trees B --refs STEP=faa ... --decoys faa --members-fa faa --step-decoys STEP=faa ...
                       --outgroups faa --wa Q03149 --out-json J --out-anchor TSV
Output JSON: per step trees_with_target, n_exact_same_target, median Jaccard (over trees with a target, as bin/step5_bootstrap.py),
root rule counts, and per anchor the number of trees in which it lies inside each step target."""
import argparse
import importlib.util
import json
import sys
from collections import Counter
from pathlib import Path

BIN = Path(sys.argv[0]).resolve().parents[2] / "bin"


def load(name):
    spec = importlib.util.spec_from_file_location(name, BIN / f"{name}.py")
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


sb = load("step5_bootstrap")
sj, sp = sb.sj, sb.sp


def facts(upo, newick, step_refs, decoys, members, outgroups, step_decoys):
    top, sides = sb.sides_of_tree(upo, newick)
    targets = sj.define_joint_targets(sides, step_refs, decoys, outgroups, members, None, step_decoys)
    return {"targets": targets, "root_clade": frozenset(outgroups) in sides, "n_leaves": len(top.leaves()), "sides": sides}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--best-tree", required=True)
    ap.add_argument("--bs-trees", required=True)
    ap.add_argument("--refs", nargs="+", required=True)
    ap.add_argument("--decoys", required=True)
    ap.add_argument("--members-fa", required=True)
    ap.add_argument("--step-decoys", nargs="+", required=True)
    ap.add_argument("--outgroups", required=True)
    ap.add_argument("--wa", default="Q03149")
    ap.add_argument("--out-json", required=True)
    ap.add_argument("--out-anchor", required=True)
    a = ap.parse_args()
    upo = sp.load_upo()
    step_refs = sb._ref_sets(dict(x.split("=", 1) for x in a.refs))
    decoys = set(sp.ids_in_fasta(a.decoys))
    members = set(sp.ids_in_fasta(a.members_fa))
    outgroups = set(sp.ids_in_fasta(a.outgroups))
    sd = sb._step_decoys(dict(x.split("=", 1) for x in a.step_decoys))
    anchors = sorted(decoys | members | set().union(*step_refs.values()))
    best = facts(upo, Path(a.best_tree).read_text(), step_refs, decoys, members, outgroups, sd)
    trees = [l.strip() for l in open(a.bs_trees) if l.strip()]
    n = len(trees)
    have, jac, exact = Counter(), {}, Counter()
    root_clade, anchor_in = 0, {s: Counter() for s in step_refs}
    hep = step_refs.get("heptaketide_pks")
    wa_out = 0
    for nw in trees:
        f = facts(upo, nw, step_refs, decoys, members, outgroups, sd)
        root_clade += int(f["root_clade"])
        if hep:
            wa_out += int(a.wa not in sp.smallest_side(f["sides"], hep, ()))
        for s, t in f["targets"].items():
            if t is None:
                continue
            have[s] += 1
            for x in anchors:
                if x in t:
                    anchor_in[s][x] += 1
            if best["targets"][s] is not None:
                j = sb.jaccard(t, best["targets"][s])
                jac.setdefault(s, []).append(j)
                exact[s] += int(t == best["targets"][s])
    out = {"n_bootstrap_trees": n, "n_leaves": best["n_leaves"], "outgroups": sorted(outgroups),
           "root_rule": {"hr_pks_one_clade_in_best_tree": best["root_clade"], "bootstrap_trees_with_hr_pks_one_clade": root_clade,
                         "fraction": root_clade / n if n else None},
           "hepta_refs_smallest_side_without_wA": {"best_tree": a.wa not in sp.smallest_side(best["sides"], hep, ()) if hep else None,
                                                    "bootstrap_trees": wa_out},
           "steps": {}}
    for s in sorted(step_refs):
        j = sorted(jac.get(s, []))
        t = best["targets"][s]
        out["steps"][s] = {"target_in_best_tree": t is not None, "target_size": len(t) if t else None,
                           "target_fraction_of_leaves": len(t) / best["n_leaves"] if t else None,
                           "trees_with_target": have[s], "n_exact_same_target": exact[s],
                           "median_jaccard_with_best_target": j[len(j) // 2] if j else None}
    Path(a.out_json).write_text(json.dumps(out, indent=1) + "\n")
    with open(a.out_anchor, "w") as fo:
        fo.write("anchor\trole\tstep\tin_best_target\tbootstrap_trees_in_target\tof\n")
        for s in sorted(step_refs):
            for x in anchors:
                role = ("reference" if x in set().union(*step_refs.values()) else "decoy" if x in decoys else "named")
                fo.write(f"{x}\t{role}\t{s}\t{int(best['targets'][s] is not None and x in best['targets'][s])}\t{anchor_in[s][x]}\t{n}\n")


if __name__ == "__main__":
    main()
