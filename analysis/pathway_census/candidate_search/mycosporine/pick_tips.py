#!/usr/bin/env python3
"""Pick tips per family: best hit per genome (union of Phaffia and older query hits), top N by bitscore.
Usage: pick_tips.py RESULTDIR N"""
import sys, pathlib
R = pathlib.Path(sys.argv[1]); N = int(sys.argv[2])
best = {}
for line in open(R / "diamond_hits.tsv"):
    q, s, pid, aln, qlen, slen, qs, qe, ss, se, ev, bit = line.rstrip("\n").split("\t")
    fam = q.split("|")[0]
    qcov = (int(qe)-int(qs)+1)/int(qlen); scov = (abs(int(se)-int(ss))+1)/int(slen)
    if float(ev) > 1e-20 or qcov < .5 or scov < .5: continue
    k = (fam, s.split("_")[0]); b = float(bit)
    if k not in best or b > best[k][0]: best[k] = (b, s)
for fam in ("DDGS", "OMT", "ATPG"):
    rows = sorted((v for (f, _), v in best.items() if f == fam), reverse=True)
    print(fam, "genomes with a hit:", len(rows), "tips kept:", min(N, len(rows)))
    open(R / f"tips_{fam}.ids", "w").write("".join(s + "\n" for _, s in rows[:N]))
