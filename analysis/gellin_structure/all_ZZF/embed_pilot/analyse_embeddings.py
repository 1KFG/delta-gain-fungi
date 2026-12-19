#!/usr/bin/env python3
"""Can ESM2 embeddings separate gellin Gll domains (pos) from non-gellin ricin-B domains (negA)?
Score of a domain = max cosine similarity to a reference set of Gll domains from OTHER genera (and, for lineage tests, from other lineages).
Reports AUROC. Baseline: Gll HMM bit score from hmmsearch -E 10 (0 if no hit). The HMM baseline is partly circular: positives were
defined by an HMM hit at i-E<=1e-3, negA by no hit. ambB (proteins with 1-2 Gll hits) are unlabelled and only described."""
import numpy as np, collections
E=np.load('emb.npy'); ids=[l.strip() for l in open('emb_ids.txt')]
E=E/np.linalg.norm(E,axis=1,keepdims=True)
f=[i.split('|') for i in ids]; grp=np.array([x[0] for x in f]); prot=np.array([x[1] for x in f]); sub=np.array([x[3] for x in f]); gen=np.array([x[4] for x in f])
hm={}
for l in open('hmm_scores.tbl'):
    if l[0]!='#': p=l.split(); hm[p[0]]=max(hm.get(p[0],0),float(p[5]))
hmm=np.array([hm.get(i,0.0) for i in ids])   # full-sequence score of each domain sequence (header is the id up to first space)
def auroc(pos,neg):
    s=np.concatenate([pos,neg]); r=s.argsort().argsort()+1
    # average ranks for ties
    u,inv,c=np.unique(s,return_inverse=True,return_counts=True); cs=np.cumsum(c); avg=(cs-c+1+cs)/2; r=avg[inv]
    return (r[:len(pos)].sum()-len(pos)*(len(pos)+1)/2)/(len(pos)*len(neg))
S=E@E.T
def maxsim(q,ref_mask,excl_genus=True):
    out=[]
    for i in q:
        m=ref_mask.copy()
        if excl_genus: m&=(gen!=gen[i])
        m&=(prot!=prot[i])
        out.append(S[i][m].max() if m.any() else np.nan)
    return np.array(out)
P=grp=='pos'; N=grp=='negA'; B=grp=='ambB'
posi=np.where(P)[0]; negi=np.where(N)[0]; bi=np.where(B)[0]
print('n pos',P.sum(),'negA',N.sum(),'ambB',B.sum())
print('pos by subphylum:',dict(collections.Counter(sub[P])))
print('negA by subphylum (top):',collections.Counter(sub[N]).most_common(6))
lineages={'Mucoromycotina':sub=='Mucoromycotina','Mortierellomycotina':sub=='Mortierellomycotina','Chytridiomycotina':sub=='Chytridiomycotina'}
print('\nTest 1: leave-genus-out, reference = all other Gll domains')
ref=P
sp=maxsim(posi,ref); sn=maxsim(negi,ref,False)
print(f'  all positives vs negA: AUROC embedding {auroc(sp,sn):.3f};  Gll-HMM score {auroc(hmm[posi],hmm[negi]):.3f} (circular)')
print('\nTest 2: leave-lineage-out. Reference = Mucoromycotina Gll domains only; query = Gll domains of another lineage')
refM=P&lineages['Mucoromycotina']
snM=maxsim(negi,refM,False)
for nm in ('Mortierellomycotina','Chytridiomycotina'):
    q=np.where(P&lineages[nm])[0]
    if len(q)==0: continue
    sq=maxsim(q,refM,False)
    print(f'  {nm} (n={len(q)}): AUROC vs negA {auroc(sq,snM):.3f}; Gll-HMM score {auroc(hmm[q],hmm[negi]):.3f} (circular); median max-cos {np.median(sq):.3f} vs negA {np.median(snM):.3f}')
q=np.where(P&lineages['Mucoromycotina'])[0]; sq=maxsim(q,refM,True)
print(f'  Mucoromycotina leave-genus-out (n={len(q)}): AUROC vs negA {auroc(sq,snM):.3f}')
print('\nNegatives from the same lineages (hardest case), reference = all positives of other genera:')
for nm in ('Mucoromycotina','Mortierellomycotina','Chytridiomycotina'):
    q=np.where(P&lineages[nm])[0]; n2=np.where(N&lineages[nm])[0]
    if len(q) and len(n2): print(f'  {nm}: pos n={len(q)} vs negA n={len(n2)}: AUROC {auroc(maxsim(q,P),maxsim(n2,P,False)):.3f}')
print('\nTest 3 (descriptive): ambB = proteins with 1-2 Gll hits, unlabelled')
sB=maxsim(bi,P,False); thr_neg95=np.percentile(sn,95); thr_pos5=np.percentile(sp,5)
print(f'  ambB n={len(bi)}: median max-cos {np.median(sB):.3f}; negA median {np.median(sn):.3f}, pos median {np.median(sp):.3f}')
print(f'  ambB above the 95th percentile of negA ({thr_neg95:.3f}): {(sB>thr_neg95).sum()} ({(sB>thr_neg95).mean():.2f}); above the 5th percentile of positives ({thr_pos5:.3f}): {(sB>=thr_pos5).sum()} ({(sB>=thr_pos5).mean():.2f})')
print('  by subphylum, fraction of ambB above negA 95th pct:',{k:f'{(sB[sub[bi]==k]>thr_neg95).sum()}/{(sub[bi]==k).sum()}' for k,_ in collections.Counter(sub[bi]).most_common(6)})
print('  negA domains above the 95th pct of negA by definition: 5%; negA above the 5th percentile of positives:',f'{(sn>=thr_pos5).sum()} of {len(sn)}')
