#!/usr/bin/env python3.12
"""Before/after table of the extraction fix (owner decision 2026-11-27).
Usage: before_after.py <tree> <old run folder> <old assign dir> <new fix folder> <scores tsv> <steps comma list> >> table
Per step: rows (proteins with a row), rows placed, rows in the target, genomes with a protein in the target; old and new.
Also: how many representatives of the tree have a different sequence in the new extraction, and extraction failures old and new."""
import csv, json, sys, os
tree, old, oad, new, scores, steps = sys.argv[1:7]
sc = list(csv.DictReader(open(scores), delimiter="\t"))
def fa(p):
    d, n, b = {}, None, []
    if not os.path.exists(p): return d
    for l in open(p):
        if l.startswith(">"):
            if n: d[n] = "".join(b)
            n, b = l[1:].split()[0], []
        else: b.append(l.strip())
    if n: d[n] = "".join(b)
    return d
def calls(dirn, step):
    p = f"{dirn}/assign.{step}.tsv"
    if not os.path.exists(p): return None
    return {r["query"]: r["our_clade"] for r in csv.DictReader(open(p), delimiter="\t")}
for step in steps.split(","):
    rows = [r["protein_id"] for r in sc if r["score_" + step]]
    out = [tree, step, str(len(rows))]
    for dirn in (oad, new):
        c = calls(dirn, step)
        if c is None:
            out += ["no clade", "", ""]; continue
        placed = [p for p in rows if p in c]
        tg = [p for p in placed if c[p] == "target"]
        out += [str(len(placed)), str(len(tg)), str(len({p.split("_")[0] for p in tg}))]
    print("\t".join(out))
o, n = fa(old + "/domains.faa"), fa(new + "/domains.faa")
reps = [l.strip() for l in open(new + "/rep_ids.txt") if l.strip()]
diff = sum(1 for r in reps if r in o and r in n and o[r] != n[r]); miss_new = sum(1 for r in reps if r not in n); miss_old = sum(1 for r in reps if r not in o)
dom_diff = sum(1 for k in n if k in o and o[k] != n[k]); only_new = sum(1 for k in n if k not in o); only_old = sum(1 for k in o if k not in n)
fo = json.load(open(old + "/extract_summary.json")); fn = json.load(open(new + "/extract_summary.json"))
print(f"#EXTRA\t{tree}\treps={len(reps)}\treps_with_different_sequence={diff}\treps_missing_in_new={miss_new}\treps_missing_in_old={miss_old}\tdomains_old={len(o)}\tdomains_new={len(n)}\tdomains_different_sequence={dom_diff}\textracted_only_in_new={only_new}\textracted_only_in_old={only_old}\tfailures_old={fo['failures']}\tfailures_new={fn['failures']}\tby_cause_new={fn.get('failures_by_cause')}")
