#!/usr/bin/env python3.12
"""Write full_queries.faa (full-length proteins from the BFD seqdb) for the ids in $SCRATCH_LT/groups.tsv. Run from analysis/pathway_census."""
import os, gzip, hashlib, collections
SEQDB = "/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/seqdb/proteins"
S = os.environ["SCRATCH_LT"] + "/"
ids = [l.split("\t")[0] for l in list(open(S + "groups.tsv"))[1:]]
by = collections.defaultdict(set)
for i in ids: by[i.split("_")[0]].add(i)
n = 0
with open(S + "full_queries.faa", "w") as out:
    for lt, want in by.items():
        f = f"{SEQDB}/{hashlib.sha1(lt.encode()).hexdigest()[:2]}/{lt}.proteins.fa.gz"
        name = None; seq = []
        def flush():
            global n
            if name in want: out.write(f">{name}\n{''.join(seq)}\n"); n += 1
        for line in gzip.open(f, "rt"):
            if line.startswith(">"):
                flush(); name = line[1:].split()[0]; seq = []
            else: seq.append(line.strip())
        flush()
print("written", n, "of", len(ids))
