#!/usr/bin/python3.12
"""Convert a hmmalign Stockholm file to aligned FASTA keeping only match-state columns (RF line != '.')."""
import sys
seqs={};rf=''
for l in open(sys.argv[1]):
    l=l.rstrip('\n')
    if l.startswith('#=GC RF'): rf+=l.split(None,2)[2]
    elif l and l[0] not in '#/': n,s=l.split(None,1); seqs[n]=seqs.get(n,'')+s
keep=[i for i,c in enumerate(rf) if c!='.']
with open(sys.argv[2],'w') as f:
    for n,s in seqs.items(): f.write('>'+n+'\n'+''.join(s[i].upper().replace('.','-') for i in keep)+'\n')
print('match columns kept:',len(keep),'of',len(rf))
