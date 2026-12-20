#!/usr/bin/python3.12
"""Compare the FoldMason alignment with an hmmalign alignment of the same sequences (residue-pair F1, and the Nguyen FF site).
usage: foldmason_vs_hmmalign.py foldmason/fm_aa.fa <hmmalign stockholm of the ungapped fm sequences>
Make the stockholm: strip gaps from fm_aa.fa, then `hmmalign --amino -o x.sto bfd/gll.hmm seqs.fa`."""
import sys,collections,itertools,statistics
from Bio import AlignIO
fm={r.id:str(r.seq) for r in AlignIO.read(sys.argv[1],'fasta')}
seqs=collections.OrderedDict(); rf=''
for l in open(sys.argv[2]):
    l=l.rstrip('\n')
    if l.startswith('#=GC RF'): rf+=l.split(None,2)[2]
    elif l and l[0] not in '#/': n,s=l.split(None,1); seqs[n]=seqs.get(n,'')+s
mc={i for i,c in enumerate(rf) if c!='.'}
def cols_fm(s):
    k=0;d={}
    for j,c in enumerate(s):
        if c!='-': k+=1; d[k]=j
    return d
def cols_hm(s):
    k=0;d={}
    for j,c in enumerate(s):
        if c.isalpha():
            k+=1
            if j in mc and c.isupper(): d[k]=j
    return d
F={n:cols_fm(fm[n]) for n in fm}; H={n:cols_hm(seqs[n]) for n in fm}
def pairs(C,a,b):
    inv={c:i for i,c in C[b].items()}
    return {(i,inv[c]) for i,c in C[a].items() if c in inv}
ids=list(fm); tp=fp=fn=0; per={}
for a,b in itertools.combinations(ids,2):
    pf,ph=pairs(F,a,b),pairs(H,a,b); t=len(pf&ph); tp+=t; fp+=len(ph-pf); fn+=len(pf-ph); per[(a,b)]=(t,len(pf),len(ph))
P=tp/(tp+fp); R=tp/(tp+fn); print('pairs: foldmason %d hmmalign %d shared %d  F1 %.2f'%(tp+fn,tp+fp,tp,2*P*R/(P+R)))
f1=lambda t,a,b: 2*t/(a+b) if a+b else 0
v=[f1(*x) for x in per.values()]; print('per pair F1 median %.2f min %.2f max %.2f (n=%d)'%(statistics.median(v),min(v),max(v),len(v)))
cm=[f1(*x) for (a,b),x in per.items() if {a[:4],b[:4]}=={'Crep','Muco'}]; mm=[f1(*x) for (a,b),x in per.items() if a[:4]==b[:4]=='Muco']
print('chytrid-Mucor median %.2f (n=%d); Mucor-Mucor median %.2f (n=%d)'%(statistics.median(cm),len(cm),statistics.median(mm),len(mm)))
sq=''.join(c for c in fm['Muco_G1'] if c!='-'); p=sq.index('SFFARR')+1
for label,res in (('F124',p+1),('F125',p+2)):
    row=[]
    for n in ids:
        if n=='Muco_G1': continue
        pf=dict(pairs(F,'Muco_G1',n)); ph=dict(pairs(H,'Muco_G1',n)); s=''.join(c for c in fm[n] if c!='-')
        row.append((n,s[pf[res]-1] if res in pf else '-',s[ph[res]-1] if res in ph else '-'))
    print(label,'agree',sum(a==b for _,a,b in row),'of',len(row),'| differ:',[x for x in row if x[1]!=x[2]])
