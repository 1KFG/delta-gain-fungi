#!/usr/bin/env python3
"""Build queries.faa: three Phaffia reference proteins (PMID 36983003) and the
three Pyrenophora/Aspergillus family-level queries of the earlier Mycosporine
folder. Ids: <family>|<origin>|<accession>. Usage: build_queries.py OUTDIR"""
import sys, pathlib
ROOT = pathlib.Path("/bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi_wt_realdata/analysis/pathway_census")
OLD = pathlib.Path("/bigdata/stajichlab/shared/projects/Mycosporine/query.pep")

def records(path):
    name, seq = None, []
    for line in open(path):
        line = line.rstrip()
        if line.startswith(">"):
            if name: yield name, "".join(seq)
            name, seq = line[1:], []
        elif line: seq.append(line)
    if name: yield name, "".join(seq)

out = pathlib.Path(sys.argv[1]); out.mkdir(parents=True, exist_ok=True)
want = {("ddgs", "WEV88679.1"): "DDGS", ("omt", "WEV88680.1"): "OMT", ("atp_grasp_ligase", "WEV88681.1"): "ATPG"}
n = 0
with open(out / "queries.faa", "w") as fh:
    for (step, acc), fam in want.items():
        for name, seq in records(ROOT / "refs" / "mycosporine" / f"{step}.faa"):
            if name.split()[0] == acc:
                fh.write(f">{fam}|phaffia|{acc}\n{seq}\n"); n += 1
    for name, seq in records(OLD):
        fam = name.split("__")[0]
        acc = name.split()[0].split("__")[1]
        fh.write(f">{fam}|older|{acc}\n{seq}\n"); n += 1
assert n == 6, n
print("wrote", n, "queries")
