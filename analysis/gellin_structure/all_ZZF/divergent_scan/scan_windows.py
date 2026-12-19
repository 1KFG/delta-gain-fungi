#!/usr/bin/env python3
"""Tile every protein in targets.faa.gz into 150-aa windows (step 75, last window anchored at the C-terminus), embed with ESM2-650M (mean-pooled last layer),
score each window = max cosine to the 917 reference Gll-domain embeddings (embed_pilot/emb.npy, group 'pos') from OTHER genera than the protein's own.
Writes out/shard_NNNN.tsv (protein_id, start, score), 1000 proteins per shard; finished shards are skipped, so the job is resumable."""
import gzip, os, sys, time, numpy as np, torch
from transformers import AutoTokenizer, EsmModel
W,STEP,SH,BS=150,75,1000,512
H='/bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi/analysis/gellin_structure/all_ZZF/'
E=np.load(H+'embed_pilot/emb.npy'); ids=[l.strip() for l in open(H+'embed_pilot/emb_ids.txt')]
pos=[i for i,x in enumerate(ids) if x.startswith('pos|')]
ref=E[pos]; ref=ref/np.linalg.norm(ref,axis=1,keepdims=True); rgen=np.array([ids[i].split('|')[4] for i in pos])
gid={g:k for k,g in enumerate(sorted(set(rgen)))}; rg=torch.tensor([gid[g] for g in rgen]).cuda()
ref=torch.tensor(ref,dtype=torch.float16).cuda()
prots=[];k=None
with gzip.open('targets.faa.gz','rt') as f:
    for l in f:
        l=l.strip()
        if l.startswith('>'): k=l[1:]; prots.append([k,[]])
        else: prots[-1][1].append(l)
prots=[(a,''.join(b)) for a,b in prots]
name='facebook/esm2_t33_650M_UR50D'
tok=AutoTokenizer.from_pretrained(name); m=EsmModel.from_pretrained(name).eval().cuda().half()
def windows(s):
    L=len(s); st=list(range(0,L-W+1,STEP))
    if st[-1]!=L-W: st.append(L-W)
    return st
t0=time.time(); nwin=0
for sh in range(0,len(prots),SH):
    fn=f'out/shard_{sh//SH:04d}.tsv'
    if os.path.exists(fn): continue
    items=[]   # (protein, start, seq, genusid)
    for hd,s in prots[sh:sh+SH]:
        p=hd.split('|'); g=gid.get(p[2],-1)
        for a in windows(s): items.append((hd.split('|')[0]+'|'+p[3],a,s[a:a+W],g))
    res=[]
    with torch.no_grad():
        for b in range(0,len(items),BS):
            ch=items[b:b+BS]
            t=tok([x[2] for x in ch],return_tensors='pt',padding=True).to('cuda')
            h=m(**t).last_hidden_state.float(); mask=t['attention_mask'].clone(); mask[:,0]=0
            mask[torch.arange(len(ch)),t['attention_mask'].sum(1)-1]=0
            e=(h*mask.unsqueeze(-1)).sum(1)/mask.sum(1,keepdim=True); e=torch.nn.functional.normalize(e,dim=1).half()
            sim=(e@ref.T).float(); g=torch.tensor([x[3] for x in ch]).cuda()
            sim[(rg[None,:]==g[:,None])]=-1.0
            res.extend(sim.max(1).values.cpu().tolist())
    with open(fn+'.tmp','w') as o:
        for x,sc in zip(items,res): o.write(f'{x[0]}\t{x[1]}\t{sc:.4f}\n')
    os.rename(fn+'.tmp',fn); nwin+=len(items)
    print(f'shard {sh//SH} done: {len(items)} windows; total {nwin}; {time.time()-t0:.0f}s',flush=True)
print('all done')
