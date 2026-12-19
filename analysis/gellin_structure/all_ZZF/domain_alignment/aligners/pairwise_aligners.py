#!/usr/bin/env python3
"""Residue-pair agreement (F1 over 3000 random sequence pairs) between every two domain alignments, incl. hmmalign match residues."""
import random, glob, os, itertools
D='/bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi/analysis/gellin_structure/all_ZZF/domain_alignment/'
def fa(f):
    d={};k=None
    for l in open(f):
        l=l.strip()
        if l.startswith('>'): k=l[1:].split()[0]; d[k]=[]
        elif k: d[k].append(l)
    return {a:''.join(b) for a,b in d.items()}
A={os.path.basename(f)[:-4]:fa(f) for f in sorted(glob.glob(D+'aligners/*.afa'))}
A['hmmalign']=fa(D+'gll_domains_87.match.afa')   # match columns only: inserts are unaligned residues
cm={n:{k:[i if c not in '-.' else None for i,c in enumerate(v)] for k,v in a.items()} for n,a in A.items()}
# residue index -> column
rc={n:{k:[i for i,c in enumerate(v) if c not in '-.'] for k,v in a.items()} for n,a in A.items()}
# hmmalign match-only file drops insert residues, so restrict to residues present in hmmalign for every aligner
ref=A['hmmalign']
ids=list(ref); random.seed(2); pairs=random.sample(list(itertools.combinations(ids,2)),3000)
def ps(n,a,b,keep):
    da={};
    for r,c in enumerate(rc[n][a]): da[c]=r
    return {(da[c],j) for j,c in enumerate(rc[n][b]) if c in da}
# map residues of match-only hmmalign to original residue indexes: use ungapped aligned sequences
import re
full=fa(D+'gll_domains_87.faa')
STO={};RF=''
for l in open(D+'gll_domains_87.hmmalign.sto'):
    l=l.rstrip('\n')
    if l.startswith('#=GC RF'): RF+=l.split()[-1]
    elif l and not l.startswith('#') and l!='//':
        a_,b_=l.split(None,1); STO[a_]=STO.get(a_,'')+b_.strip()
def resmap(a):
    """index in the input domain sequence of each match-column residue; hmmalign --trim removes end residues, so use the exact offset"""
    v=STO[a]; allres=''.join(c for c in v if c.isalpha()).upper()
    off=full[a].find(allres); assert off>=0 and full[a].count(allres)==1,a
    idx=[];n=0
    for c,r in zip(v,RF):
        if c.isalpha():
            if r=='x': idx.append(off+n)
            n+=1
    kept=ref[a].replace('-','')
    assert len(idx)==len(kept) and all(full[a][i]==ch for i,ch in zip(idx,kept)),a
    return idx
RM={a:resmap(a) for a in ids}
def pairs_of(n,a,b):
    if n=='hmmalign': ca,cb=rc[n][a],rc[n][b]; ia,ib=RM[a],RM[b]
    else: ca,cb=rc[n][a],rc[n][b]; ia=ib=None
    da={c:i for i,c in enumerate(ca)}
    out=set()
    for j,c in enumerate(cb):
        if c in da:
            i=da[c]
            out.add((ia[i] if ia else i, ib[j] if ib else j))
    return out
names=list(A); res={}
for a,b in pairs:
    P={n:pairs_of(n,a,b) for n in names}
    ma={i for i in RM[a]}; mb={i for i in RM[b]}
    for n in names:
        if n!='hmmalign': P[n]={(i,j) for i,j in P[n] if i in ma and j in mb}
    for x,y in itertools.combinations(names,2):
        t=len(P[x]&P[y]); r=res.setdefault((x,y),[0,0,0]); r[0]+=t; r[1]+=len(P[x]); r[2]+=len(P[y])
print('F1 of residue-pair agreement (restricted to residues in hmmalign match columns)')
print(' '*18+' '.join(f'{n[:9]:>9s}' for n in names))
for x in names:
    row=[]
    for y in names:
        if x==y: row.append('     -   '); continue
        k=(x,y) if (x,y) in res else (y,x); t,p,q=res[k]; row.append(f'{2*t/(p+q):9.3f}')
    print(f'{x:18s}'+' '.join(row))
