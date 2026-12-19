#!/usr/bin/env python3
"""Cut Gll domains (hmmsearch i-E<=1e-3) out of the 87 selected proteins; write fasta named <taxon>/<from>-<to>."""
import sys
R='/bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi/analysis/gellin_structure/all_ZZF/'
seq={};k=None
for l in open(R+'alignment/selected.faa'):
    l=l.strip()
    if l.startswith('>'): k=l[1:].split()[0].split('|')[0]; seq[k]=[]
    elif k: seq[k].append(l)
seq={a:''.join(b) for a,b in seq.items()}
tx={}
for l in open(R+'alignment/tree/taxon_map.tsv'):
    new,old=l.rstrip('\n').split('\t'); tx[old.split('|')[0]]=new
n=0
with open('gll_domains_87.faa','w') as o:
    for l in open(R+'gll_bfd_wide/gll_domains_all.tsv'):
        f=l.rstrip('\n').split('\t')
        if f[0] in seq and float(f[3])<=1e-3:
            a,b=int(f[7]),int(f[8]); o.write(f">{tx.get(f[0],f[0])}/{a}-{b}\n{seq[f[0]][a-1:b]}\n"); n+=1
print(n,'domains')
