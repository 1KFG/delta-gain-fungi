#!/usr/bin/env python3.12
"""Copper-site check of laccase-family candidates. Run from analysis/pathway_census.
Input: candidates added (mafft --add --keeplength) to results/step5/<...>/ref_set.aln.faa; table of sequence id -> group; the 12 non-Cryptococcus references.
Core His set = alignment columns where at least 11 of the 12 references have the same His, not counting the 4 disulfide Cys. T1 site = the His-Cys-His columns of the reference motif H-C-H-x3-H-x4-[LFM]; axial residue = column of residue 483 of Q12718 (12th residue from the first His of the motif).
Writes OUT_TSV (per sequence) and prints counts per group.
Usage: ligand_check.py ALN GROUPS_TSV REFS_FAA OUT_TSV"""
import sys, csv, collections, re
from Bio import SeqIO
aln, groups, refsfa, out = sys.argv[1:5]
A = {r.id: str(r.seq).upper() for r in SeqIO.parse(aln, "fasta")}
refs = [r.id for r in SeqIO.parse(refsfa, "fasta")]
G = {l.split("\t")[0]: l.rstrip().split("\t")[1] for l in list(open(groups))[1:]}
ctl = {"P38993": "decoy_Fet3", "Q8LPL3": "decoy_AAO", "Q4WZB4": "decoy_Abr1", "Q0CCX6": "decoy_gedJ", "P0DYC3": "decoy_phlC", "P00450": "decoy_ceruloplasmin",
       "Q55P57": "ref_Cryptococcus", "J9VY90": "ref_Cryptococcus", "J9VQZ4": "ref_Cryptococcus", "Q40588": "outgroup_plantAAO", "P14133": "outgroup_plantAAO", "P37064": "outgroup_plantAAO",
       "G2WR51": "outgroup_ascomycete_MCO", "Q0UHZ8": "outgroup_ascomycete_MCO", "A0A0B2WJN5": "outgroup_ascomycete_MCO"}
for r in refs: G[r] = "ref_laccase12"
for k, v in ctl.items():
    if k in A: G[k] = v
L = len(next(iter(A.values())))
his, cys = [], []
for i in range(L):
    aa, n = collections.Counter(A[r][i] for r in refs).most_common(1)[0]
    if aa == "H" and n >= 11: his.append(i)
    if aa == "C" and n >= 11: cys.append(i)
q = A["Q12718"]; res2col = {}; k = 0
for i, ch in enumerate(q):
    if ch != "-": k += 1; res2col[k] = i
# T1 Cys = last Cys column that has His at col(res472) and col(res474) in the reference; take res 473 of Q12718
t1c, t1h1, t1h2, ax = res2col[473], res2col[472], res2col[474], res2col[483]
assert q[t1c] == "C" and q[t1h1] == "H" and q[t1h2] == "H", (q[t1h1], q[t1c], q[t1h2])
print(f"core His columns: {len(his)}; Cys columns (T1 Cys + disulfide): {len(cys)}; T1 columns H,C,H = {t1h1},{t1c},{t1h2}; axial column {ax} (reference residue {q[ax]})")
rows = []
for sid, grp in G.items():
    if sid not in A: continue
    s = A[sid]
    rows.append((sid, grp, sum(s[i] == "H" for i in his), len(his), s[t1h1] + s[t1c] + s[t1h2], s[ax], sum(s[i] == "C" for i in cys if i != t1c), len(cys) - 1, len(s.replace("-", ""))))
with open(out, "w") as f:
    w = csv.writer(f, delimiter="\t"); w.writerow(["id", "group", "core_His_present", "core_His_expected", "T1_H_C_H", "axial", "disulfide_Cys_present", "disulfide_Cys_expected", "length"]); w.writerows(rows)
by = collections.defaultdict(list)
for r in rows: by[r[1]].append(r)
print(f"{'group':26s} {'n':>4s} {'all_13His':>9s} {'T1=HCH':>7s} {'HCH+13His':>10s} {'axial L/F/M':>11s} {'3-4_disulf':>10s}")
for g, v in sorted(by.items()):
    n = len(v); a = sum(x[2] == len(his) for x in v); t = sum(x[4] == "HCH" for x in v); b = sum(x[2] == len(his) and x[4] == "HCH" for x in v)
    ax_ = collections.Counter(x[5] for x in v); axok = sum(ax_[c] for c in "LFM"); d = sum(x[6] >= 3 for x in v)
    print(f"{g:26s} {n:4d} {a:9d} {t:7d} {b:10d} {axok:11d} {d:10d}   axial:{dict(ax_.most_common(4))}")
