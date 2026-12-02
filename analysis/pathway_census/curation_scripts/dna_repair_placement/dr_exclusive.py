#!/usr/bin/python3.12
"""Exclusive target calls per step (PROVISIONAL). Targets of two steps on one tree can share leaves (the largest side that holds the references of a step
and none of another step is not unique when a step has one reference). For every step S with rows: proteins with a row of S, proteins whose call under the clade
file of S is `target`, and of those the proteins that are NOT `target` under the clade file of any other step of the tree (exclusive).
Run from analysis/pathway_census. Output: results/step5/dna_repair/{os.environ.get("DR_SUFFIX","")}step_exclusive.PROVISIONAL.tsv"""
import csv, os, sys
R = "results/step5/" + os.environ.get("DR_RESDIR", "dna_repair")
trees = list(csv.DictReader(open(os.environ.get("DR_TREES", "curation_scripts/dna_repair_placement/trees.tsv")), delimiter="\t"))
out = []
for t in trees:
    T = t["tree"]; steps = t["steps"].split(",")
    calls = {}
    for s in steps:
        f = f"{R}/{T}/assign.{s}.tsv"
        if not os.path.exists(f): continue
        calls[s] = {r["query"]: r["our_clade"] for r in csv.DictReader(open(f), delimiter="\t")}
    for s in steps:
        if s not in calls: continue
        rows = {l.split("\t")[0] for l in open(f"{R}/{T}/candidates_step.{s}.tsv") if not l.startswith("protein_id")}
        n = nt = ne = 0
        for p in rows:
            c = calls[s].get(p)
            if c is None: continue
            n += 1
            if c == "target":
                nt += 1
                if not any(calls[o].get(p) == "target" for o in calls if o != s): ne += 1
        out.append([T, s, len(rows), n, nt, ne])
with open(f"{R}/{os.environ.get("DR_SUFFIX","")}step_exclusive.PROVISIONAL.tsv", "w") as fo:
    fo.write("tree\tstep\trows\trows_placed\tin_target\tin_target_only_of_this_step\n")
    for r in out: fo.write("\t".join(map(str, r)) + "\n")
for r in out:
    if r[4] != r[5]: print(r)
