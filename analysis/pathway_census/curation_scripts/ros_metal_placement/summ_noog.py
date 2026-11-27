#!/usr/bin/env python3.12
"""Per-step counts of the no-outgroup re-run. Usage: summ_noog.py <run folder> <scores tsv> <steps comma list> <out tsv> [nox_steps comma list]
Rows: proteins with a row of the step (denominator). Columns: target, other side, unassigned, not placed (extraction failure).
With nox_steps (NOX tree): for the ferric_reductase step also `proteins_with_hit_excl_nox_type` = ferric_reductase hits minus the proteins placed in a NOX target
(a protein is NOX-type when its call is `target` in a nox_* clade file). The rows are kept in all other columns; nothing is deleted."""
import csv, sys, collections
run, scores, steps, out = sys.argv[1:5]
nox = sys.argv[5].split(",") if len(sys.argv) > 5 else []
steps = steps.split(",")
sc = {r["protein_id"]: r for r in csv.DictReader(open(scores), delimiter="\t")}
A = {}
for s in steps:
    try:
        A[s] = {r["query"]: r["our_clade"] for r in csv.DictReader(open(f"{run}/no_outgroup/assign.{s}.tsv"), delimiter="\t")}
    except FileNotFoundError:
        pass
rows = []
for s in steps:
    hit = [p for p, r in sc.items() if r["score_" + s]]
    if s not in A:
        rows.append([s, len(hit), "no clade", "", "", "", ""]); continue
    c = collections.Counter(A[s].get(p, "not_placed") for p in hit)
    other = c.get("decoy", 0) + c.get("outgroup", 0)
    ex = ""
    if s == "ferric_reductase" and nox:
        isnox = {p for p in hit if any(A.get(n, {}).get(p) == "target" for n in nox)}
        ex = len(hit) - len(isnox)
        c["nox_type_placements"] = len(isnox)
    rows.append([s, len(hit), c.get("target", 0), other, c.get("unassigned", 0), c.get("not_placed", 0), ex])
with open(out, "w") as fo:
    fo.write("step\tproteins_with_hit\ttarget\tother_side\tunassigned\tnot_placed\tproteins_with_hit_excl_nox_type\n")
    for r in rows:
        fo.write("\t".join(map(str, r)) + "\n")
print(open(out).read())
if nox:
    isn = {p for p in sc if any(A.get(n, {}).get(p) == "target" for n in nox) and sc[p]["score_ferric_reductase"]}
    print("ferric_reductase hits that are in a NOX target:", len(isn))
    allg = {p.split("_")[0] for p, r in sc.items() if r["score_ferric_reductase"]}
    remg = {p.split("_")[0] for p, r in sc.items() if r["score_ferric_reductase"] and p not in isn}
    print("genomes with a ferric_reductase hit:", len(allg), "; with a hit after excluding NOX-type proteins:", len(remg))
