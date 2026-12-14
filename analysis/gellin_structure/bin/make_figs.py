#!/usr/bin/python3.12
"""Figures for REPORT.md. Run from analysis/gellin_structure: python3.12 bin/make_figs.py"""
import csv,math,collections,statistics as st,itertools
import numpy as np
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from Bio import SeqIO
R='report/'
full={r.id:str(r.seq) for r in SeqIO.parse(R+'full_pair.fa','fasta')}
dom=collections.defaultdict(list)
for r in csv.DictReader(open(R+'gll_domains_pair.tsv'),delimiter='\t'): dom[r['prot']].append((int(r['idx']),int(r['start']),int(r['end'])))
# profile position assignment (best-scoring position HMM)
best={}
for l in open(R+'pos_scan.dom'):
    if l[0]=='#':continue
    x=l.split(); q=x[3]; sc=float(x[13])
    if q not in best or sc>best[q][1]: best[q]=(x[0],sc)
had={'Muco':(4935,5131),'Crep':(4818,5038)}
names={'Muco':'Mucor lusitanicus CBS 277.49\nF750FE6D_010098-T1 (5,174 aa)','Crep':'Cladochytrium replicatum JEL 714\nF3B19FD7_013580-T1 (5,075 aa)'}
def entropy(s,w=60,step=10):
    xs=[];ys=[]
    for a in range(0,len(s)-w,step):
        c=collections.Counter(s[a:a+w]); h=-sum(v/w*math.log2(v/w) for v in c.values()); xs.append(a+w/2); ys.append(h)
    return np.array(xs),np.array(ys)
# Fig 1 architecture
fig,axs=plt.subplots(2,1,figsize=(11,5.2),sharex=True)
for ax,k in zip(axs,('Muco','Crep')):
    L=len(full[k]); ax.add_patch(Rectangle((0,-0.1),L,0.2,color='#bbbbbb',zorder=1))
    for i,a,b in dom[k]:
        q=[q for q in best if q.startswith(f'{k}_d{i}_')][0]; pos,sc=best[q]
        weak = sc<50
        ax.add_patch(Rectangle((a,-0.4),b-a,0.8,color='#0072B2' if not weak else '#8fbfe0',zorder=2))
        ax.text((a+b)/2,0.55,f'd{i}\n{pos}',ha='center',va='bottom',fontsize=7)
    a,b=had[k]; ax.add_patch(Rectangle((a,-0.4),b-a,0.8,color='#D55E00',zorder=2)); ax.text((a+b)/2,0.55,'HAD-like',ha='center',va='bottom',fontsize=8,color='#D55E00')
    ax.set_ylim(-1.7,1.6); ax.set_yticks([]); ax.set_title(names[k],loc='left',fontsize=9)
    xs,ys=entropy(full[k]); ax.plot(xs,-1.65+0.9*(ys-ys.min())/(4.32-ys.min()),color='#009E73',lw=0.8); 
    for s in ('top','right','left'): ax.spines[s].set_visible(False)
axs[1].set_xlabel('residue'); fig.text(0.99,0.99,'green line: 60-aa sequence entropy (low = repetitive)',ha='right',va='top',fontsize=7,color='#009E73')
fig.tight_layout(); fig.savefig('figures/out/fig1_architecture.png',dpi=150); fig.savefig('figures/out/fig1_architecture.pdf')
# Fig 2 TM heatmap (min-normalised), chytrid domains vs Mucor G1..G10
import glob,os
tm=collections.defaultdict(dict)
for l in open(R+'fs_pair_allvall.tsv'):
    x=l.rstrip('\n').split('\t')
    if x[0]!=x[1]: tm[x[0]][x[1]]=min(float(x[3]),float(x[4]))
nm=lambda s:int(s.split('_d')[1].split('_')[0])
mu=sorted([k for k in tm if k.startswith('Muco_d')],key=nm); cr=sorted([k for k in tm if k.startswith('Crep_d')],key=nm)
M=np.array([[tm[c].get(m,0) for m in mu] for c in cr])
fig,ax=plt.subplots(figsize=(7.5,4)); im=ax.imshow(M,vmin=0.3,vmax=0.9,cmap='viridis')
ln={r.id.rsplit('_',1)[0] if False else r.id.split('_')[0]+'_'+r.id.split('_')[1]:len(r.seq) for r in SeqIO.parse(R+'gll_domains_pair.fa','fasta')}
ax.set_xticks(range(len(mu)),[f'G{nm(m)} ({ln[m]} aa)' for m in mu],fontsize=7,rotation=45); ax.set_yticks(range(len(cr)),[f'chytrid d{nm(c)} ({ln[c]} aa)' for c in cr])
for i in range(M.shape[0]):
    for j in range(M.shape[1]): ax.text(j,i,f'{M[i,j]:.2f}',ha='center',va='center',fontsize=7,color='white' if M[i,j]<0.6 else 'black')
fig.colorbar(im,label='TM-score, normalised by the longer chain'); fig.tight_layout(); fig.savefig('figures/out/fig2_tm_heatmap.png',dpi=150,bbox_inches='tight'); fig.savefig('figures/out/fig2_tm_heatmap.pdf')
# Fig 3 baselines
par=[tm[a][b] for a,b in itertools.combinations(mu,2)]
ctrl=[tm[e][m] for e in ('EparNG_u01','EparNG_u05','EparNG_u09') for m in mu if m in tm.get(e,{})]
ch=[tm[c][m] for c in cr for m in mu]
chl=[tm[c][m] for c in cr if c.split('_d')[1] in ('1','3','7') for m in mu]
ref6=tm['Muco_d1'].get('REF_6LCI_A')
fig,ax=plt.subplots(figsize=(7,3.8)); data=[par,ch,chl,ctrl]; labs=['Mucor Gi vs Gj\n(n=45)',f'chytrid vs Mucor\nall 7 domains (n={len(ch)})',f'chytrid d1,d3,d7\n(>=138 aa, n={len(chl)})',f'non-gellin ricin units\nvs Mucor (n={len(ctrl)})']
for i,d in enumerate(data): ax.scatter(np.random.default_rng(1).normal(i,0.06,len(d)),d,s=10,alpha=0.6,color='#0072B2'); ax.hlines(st.median(d),i-0.25,i+0.25,color='k')
ax.set_xticks(range(4),labs,fontsize=7); ax.set_ylabel('TM-score (longer-chain normalised)'); ax.axhline(0.5,ls=':',color='grey')
fig.tight_layout(); fig.savefig('figures/out/fig3_tm_baselines.png',dpi=150); fig.savefig('figures/out/fig3_tm_baselines.pdf')
print('medians',[round(st.median(d),2) for d in data],'n',[len(d) for d in data])
