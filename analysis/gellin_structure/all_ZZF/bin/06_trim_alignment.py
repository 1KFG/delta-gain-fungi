#!/usr/bin/env python3
"""Keep alignment columns with occupancy >= MIN_OCC. Usage: 06_trim_alignment.py in.faa out.faa [min_occ]"""
import sys
inp, out = sys.argv[1], sys.argv[2]
mo = float(sys.argv[3]) if len(sys.argv) > 3 else 0.5
names, seqs = [], []
for l in open(inp):
    l = l.rstrip()
    if l.startswith('>'): names.append(l); seqs.append([])
    elif l: seqs[-1].append(l)
seqs = [''.join(s) for s in seqs]
n, L = len(seqs), len(seqs[0])
keep = [i for i in range(L) if sum(s[i] != '-' for s in seqs) / n >= mo]
with open(out, 'w') as o:
    for nm, s in zip(names, seqs):
        t = ''.join(s[i] for i in keep)
        o.write(nm + '\n' + '\n'.join(t[j:j+80] for j in range(0, len(t), 80)) + '\n')
tr = [''.join(s[i] for i in keep) for s in seqs]
ng = sum(t.count('-') for t in tr)
short = sorted((len(t.replace('-', '')), nm[1:]) for nm, t in zip(names, tr))[:3]
print(f"seqs={n} cols_in={L} cols_kept={len(keep)} min_occ={mo} gap_frac={ng/(n*len(keep)):.3f}")
print("fewest residues kept:", short)
