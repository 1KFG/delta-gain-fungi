#!/usr/bin/env python3
"""Mean-pooled ESM2-650M (last layer) embedding of each sequence in domains.faa -> emb.npy, emb_ids.txt. Offline model cache of ProteinStructureTools."""
import torch, numpy as np
from transformers import AutoTokenizer, EsmModel
ids=[];seqs=[];k=None
for l in open('domains.faa'):
    l=l.strip()
    if l.startswith('>'): ids.append(l[1:]); seqs.append([])
    else: seqs[-1].append(l)
seqs=[''.join(s) for s in seqs]
name='facebook/esm2_t33_650M_UR50D'
tok=AutoTokenizer.from_pretrained(name); m=EsmModel.from_pretrained(name).eval().cuda().half()
order=sorted(range(len(seqs)),key=lambda i:len(seqs[i])); out=np.zeros((len(seqs),m.config.hidden_size),dtype=np.float32)
bs=32
with torch.no_grad():
    for s in range(0,len(order),bs):
        b=order[s:s+bs]; t=tok([seqs[i] for i in b],return_tensors='pt',padding=True).to('cuda')
        h=m(**t).last_hidden_state.float(); mask=t['attention_mask'].clone(); mask[:,0]=0
        for j,i in enumerate(b): mask[j,int(t['attention_mask'][j].sum())-1]=0   # drop CLS and EOS
        e=(h*mask.unsqueeze(-1)).sum(1)/mask.sum(1,keepdim=True); out[b]=e.cpu().numpy()
np.save('emb.npy',out); open('emb_ids.txt','w').write('\n'.join(ids)+'\n'); print('embedded',len(ids),out.shape)
