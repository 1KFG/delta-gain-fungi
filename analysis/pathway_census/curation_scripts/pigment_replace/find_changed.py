#!/usr/bin/env python3
"""List genomes whose protein file has an mtime later than a search start (2026-11-28).
usage: find_changed.py <searched dir> <start ISO> <out tsv> ; columns locustag proteins_path mtime"""
import csv, glob, sys, os
from datetime import datetime
d, start, out = sys.argv[1:4]
t0 = datetime.fromisoformat(start).timestamp()
n = 0
with open(out, "w") as fo:
    fo.write("locustag\tproteins_path\tmtime\n")
    for f in sorted(glob.glob(f"{d}/searched.chunk*.tsv")):
        rows = [l for l in open(f) if not l.startswith("#")]
        for r in csv.DictReader(rows, delimiter="\t"):
            n += 1
            try: m = os.stat(r["proteins_path"]).st_mtime
            except OSError: m = None
            if m is None or m > t0:
                fo.write(f"{r['locustag']}\t{r['proteins_path']}\t{datetime.fromtimestamp(m).isoformat(timespec='seconds') if m else 'MISSING'}\n")
print("searched genomes", n)
