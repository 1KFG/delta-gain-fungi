#!/usr/bin/env python3.12
"""Ferroxidase-residue test (run from analysis/pathway_census). Fet3 (P38993) ferroxidase site residues Glu185, Asp283, Tyr354, Asp409 (residue letters checked in the P38993 sequence; numbering = UniProt P38993).
Reads the full-protein alignment (mafft --add --keeplength onto ref_set.aln.faa) and the groups table; for each group counts sequences with an acidic residue (D/E) in the three acidic columns, and Tyr in the fourth.
Usage: ferroxidase_check.py ALN GROUPS_TSV REFS_FAA OUT_TSV"""
import sys, collections, csv
from Bio import SeqIO
aln, groups, refsfa, out = sys.argv[1:5]
A = {}
for r in SeqIO.parse(aln, "fasta"): A[r.id] = str(r.seq).upper()   # later (full-length) record replaces an earlier one with the same id
refs = [r.id for r in SeqIO.parse(refsfa, "fasta")]
G = {l.split("\t")[0]: l.rstrip().split("\t")[1] for l in list(open(groups))[1:]}
for r in refs: G[r] = "ref_laccase12"
for k, v in {"P38993": "decoy_Fet3", "P00450": "decoy_ceruloplasmin", "Q4WZB4": "decoy_Abr1", "Q0CCX6": "decoy_gedJ", "Q8LPL3": "decoy_AAO"}.items():
    if k in A: G[k] = v
f = A["P38993"]; col = {}; k = 0
for i, ch in enumerate(f):
    if ch != "-": k += 1; col[k] = i
want = {185: "E", 283: "D", 354: "Y", 409: "D"}
for p, aa in want.items(): assert f[col[p]] == aa, (p, f[col[p]])
rows = []
for sid, g in G.items():
    if sid in A:
        s = A[sid]; r = {p: s[col[p]] for p in want}
        rows.append((sid, g, r[185], r[283], r[354], r[409], sum(r[p] in "DE" for p in (185, 283, 409)), r[354] == "Y"))
with open(out, "w") as fh:
    w = csv.writer(fh, delimiter="\t"); w.writerow(["id", "group", "res185", "res283", "res354", "res409", "acidic_of_3", "Tyr354"]); w.writerows(rows)
by = collections.defaultdict(list)
for r in rows: by[r[1]].append(r)
print(f"{'group':26s} {'n':>4s} {'3 of 3 acidic':>13s} {'>=2 acidic':>10s} {'Tyr354':>7s} {'all four':>8s}")
for g, v in sorted(by.items()):
    print(f"{g:26s} {len(v):4d} {sum(x[6] == 3 for x in v):13d} {sum(x[6] >= 2 for x in v):10d} {sum(x[7] for x in v):7d} {sum(x[6] == 3 and x[7] for x in v):8d}")
