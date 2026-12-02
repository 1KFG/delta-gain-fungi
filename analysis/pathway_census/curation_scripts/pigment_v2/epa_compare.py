#!/usr/bin/env python3.12
"""Before/after of the epa-ng re-placement (2026-11-28). PROVISIONAL.
usage: epa_compare.py <list.tsv: name pathway step nq src> <new results dir (new/<pathway>/<name>)> <alias tsv> <out tsv> [<out transitions tsv>]
Definitions (as in pigment_replace/compare.py): placed = rows in assign.tsv; target = our_clade == target and our_lwr >= 0.5; genomes = genomes (alias prefix mapped to locustag) with >= 1 target protein."""
import csv, sys
from pathlib import Path
from collections import Counter
lst, base, alias, out = sys.argv[1:5]
trans_out = sys.argv[5] if len(sys.argv) > 5 else None
amap = {r["alias_prefix"]: r["locustag"] for r in csv.DictReader(open(alias), delimiter="\t")}
g = lambda pid: amap.get(pid.split("_")[0], pid.split("_")[0])
def tsv(p): return list(csv.DictReader((l for l in open(p) if not l.startswith("#")), delimiter="\t"))
def summ(d):
    rows = {r["query"]: (r["our_clade"], float(r["our_lwr"]), int(r["n_placements"])) for r in tsv(Path(d) / "assign.tsv")}
    lab = Counter(v[0] for v in rows.values())
    tg = [k for k, v in rows.items() if v[0] == "target" and v[1] >= 0.5]
    ge = {g(k) for k in tg}
    a = Path(d) / "assigned.PROVISIONAL.tsv"
    ag = len({g(r["protein_id"]) for r in tsv(a) if r["label"] == "assigned"}) if a.exists() else ""
    return rows, lab, len(tg), ge, ag
L = [l.rstrip("\n").split("\t") for l in open(lst) if l.strip()]
with open(out, "w") as fo, open(trans_out or "/dev/null", "w") as ft:
    fo.write("tree\tpathway\tstep\tqueries\tplaced_before\tplaced_after\tlabels_before\tlabels_after\ttarget_before\ttarget_after\tgenomes_target_before\tgenomes_target_after\tassign_steps_genomes_before\tassign_steps_genomes_after\tlabel_changes\tgenomes_lost\tgenomes_gained\tn_placements_ge7_before\tn_placements_ge7_after\n")
    ft.write("tree\ttransition\tproteins\n")
    for name, pw, step, nq, src in L:
        new = Path(base) / pw / name
        if not (new / "assign.tsv").exists():
            print("missing", name, file=sys.stderr); continue
        rb, lb, tb, gb, agb = summ(src); ra, la, ta, ga, aga = summ(new)
        common = set(rb) & set(ra)
        ch = Counter(f"{rb[k][0]}->{ra[k][0]}" for k in common if rb[k][0] != ra[k][0])
        f = lambda c: ";".join(f"{k}={v}" for k, v in sorted(c.items()))
        fo.write("\t".join(map(str, [name, pw, step, nq, len(rb), len(ra), f(lb), f(la), tb, ta, len(gb), len(ga), agb, aga, sum(ch.values()), len(gb - ga), len(ga - gb),
                  sum(1 for v in rb.values() if v[2] >= 7), sum(1 for v in ra.values() if v[2] >= 7)])) + "\n")
        for k, v in sorted(ch.items()): ft.write(f"{name}\t{k}\t{v}\n")
