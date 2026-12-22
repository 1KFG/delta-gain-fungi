#!/usr/bin/python3.12
"""Motif tables and figures 6-8 for REPORT.md. Run from analysis/gellin_structure after:
  hmmalign --amino -o motif_figs/domains_notrim.sto bfd/gll.hmm tree9/domains.fa   (no --trim, so every residue keeps its index)
  hmmalign --amino -o motif_figs/nowakowskiella_notrim.sto bfd/gll.hmm motif_figs/nowakowskiella_domains.fa   (Fig. 7 rows only; not in the 391-domain counts)
  bin/had_propagate.py (had_motifs/tails.aln, tail_motifs.tsv)
Writes motif_figs/gll_motifs.tsv, figures/out/fig6_architecture_motifs.*, fig7_gll_alignment.*, fig8_had_sites.*"""
import csv,collections,re
import numpy as np
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle,Patch
from matplotlib.lines import Line2D
from Bio import SeqIO,AlignIO
meta={r['id']:r for r in csv.DictReader(open('tree9/domains.tsv'),delimiter='\t')}
# ---- parse the untrimmed hmmalign: per sequence, per match column -> residue char and 1-based residue index in the domain
seqs=collections.OrderedDict(); rf=''
for l in open('motif_figs/domains_notrim.sto'):
    l=l.rstrip('\n')
    if l.startswith('#=GC RF'): rf+=l.split(None,2)[2]
    elif l and l[0] not in '#/': n,s=l.split(None,1); seqs[n]=seqs.get(n,'')+s
mc=[i for i,c in enumerate(rf) if c!='.']
ncol=len(mc)
char={};idx={}
for n,s in seqs.items():
    k=0; ch=[];ix=[]; 
    for i,c in enumerate(s):
        isres=c.isalpha()
        if isres: k+=1
        if i in set_mc if False else False: pass
    # second pass with a lookup for match columns
for n,s in seqs.items():
    k=0; m=set(mc); ch=[];ix=[]
    for i,c in enumerate(s):
        if c.isalpha(): k+=1
        if i in m:
            ch.append(c.upper() if c.isalpha() else '-'); ix.append(k if c.isalpha() else 0)
    char[n]=ch; idx[n]=ix
ids=list(seqs)
nonout=[n for n in ids if meta[n]['phylum']!='outgroup']
# ---- conservation and motif columns
cons=np.zeros(ncol); top=[]
for c in range(ncol):
    cnt=collections.Counter(char[n][c] for n in nonout if char[n][c]!='-'); tot=sum(cnt.values())
    cons[c]=(cnt.most_common(1)[0][1]/len(nonout)) if tot else 0; top.append(cnt.most_common(1)[0][0] if tot else '-')
# Nguyen et al. 2021 di-phenylalanine (GllA-1 F124/F125, 'ESFFARRE'): in Mucor G1 the 'SFFARR' stretch starts at match column 111 (1-based), so FF = columns 112-113 (0-based 111,112)
ffc=111
assert ''.join(char['Mucor_lusitanicus_010098|G1of10'][110:116])=='SFFARR'
fracF=lambda c:sum(char[n][c]=='F' for n in nonout)/len(nonout)
print('FF columns (profile match columns, 0-based):',ffc,ffc+1,'F fraction %.2f / %.2f'%(fracF(ffc),fracF(ffc+1)),'consensus',top[ffc],top[ffc+1])
qxw=[]
for c in range(ncol-2):
    fq=sum(char[n][c]=='Q' for n in nonout)/len(nonout); fw=sum(char[n][c+2]=='W' for n in nonout)/len(nonout)
    if fq>=0.45 and fw>=0.45: qxw.append((c,fq,fw))
print('QxW column pairs (Q fraction>=0.45 and W at +2 fraction>=0.45):',[(c,round(a,2),round(b,2)) for c,a,b in qxw])
qcols=[c for c,_,_ in qxw]
# ---- protein coordinates of each domain
def coords(n):
    r=meta[n]; a,b=int(r['start']),int(r['end'])
    if n=='Cladochytrium_replicatum|d7': a,b=1425,1562      # corrected numbering
    return a,b
def pcoord(n,k): return coords(n)[0]+k-1
rows=[]
for n in ids:
    r=meta[n]
    f1,f2=char[n][ffc],char[n][ffc+1]
    st='FF' if (f1,f2)==('F','F') else ('F.' if f1=='F' else ('.F' if f2=='F' else ('gap' if '-' in (f1,f2) else 'none')))
    q=[]
    for c in qcols:
        a,b=char[n][c],char[n][c+2]
        q.append('QxW' if (a=='Q' and b=='W') else ('Qx.' if a=='Q' else ('..W' if b=='W' else ('gap' if '-' in (a,b) else 'none'))))
    rows.append((n,r['phylum'],r['species'],st,';'.join(q),pcoord(n,idx[n][ffc]) if idx[n][ffc] else ''))
with open('motif_figs/gll_motifs.tsv','w') as f:
    f.write('id\tphylum\tspecies\tFF_state\tQxW_states\tF1_protein_pos\n'); [f.write('\t'.join(map(str,r))+'\n') for r in rows]
ffs=collections.Counter(r[3] for r in rows if r[1]!='outgroup'); print('FF state over all non-outgroup domains:',dict(ffs))
for n in ('Cladochytrium_replicatum|d1','Cladochytrium_replicatum|d3','Cladochytrium_replicatum|dX_227-355'):
    print(n,[r for r in rows if r[0]==n][0][3:5])
# ---------------- Fig 7: colour alignment for chosen rows
chy_order=['d1','dX_227-355','d2','d3','d4','d5','d6','d7']
sel=[('Chytrid (corrected) '+('dX' if k.startswith('dX') else k),'Cladochytrium_replicatum|'+k) for k in chy_order]
sel+= [(f'Mucor G{k}',f'Mucor_lusitanicus_010098|G{k}of10') for k in range(1,11)]
mort=sorted(n for n in ids if n.startswith('Entomortierella_parvispora') )
sel+= [(f'E. parvispora dom {meta[n]["idx"]}/{meta[n]["n_in_protein"]}',n) for n in mort]
sel=[(l,n) for l,n in sel if n in seqs]
# Nowakowskiella: not in the 401-domain tree set; aligned to the same profile and used in this figure only
ex=collections.OrderedDict(); erf=''
for l in open('motif_figs/nowakowskiella_notrim.sto'):
    l=l.rstrip('\n')
    if l.startswith('#=GC RF'): erf+=l.split(None,2)[2]
    elif l and l[0] not in '#/': n,s=l.split(None,1); ex[n]=ex.get(n,'')+s
emc=[i for i,c in enumerate(erf) if c!='.']; assert len(emc)==ncol
for n,s in ex.items(): char[n]=[s[i].upper() if s[i].isalpha() else '-' for i in emc]
def status(n):
    f1,f2=char[n][ffc],char[n][ffc+1]
    st='FF' if (f1,f2)==('F','F') else ('F.' if f1=='F' else ('.F' if f2=='F' else ('gap' if '-' in (f1,f2) else 'none')))
    q=[]
    for c in qcols:
        a,b=char[n][c],char[n][c+2]
        q.append('QxW' if (a=='Q' and b=='W') else ('Qx.' if a=='Q' else ('..W' if b=='W' else ('gap' if '-' in (a,b) else 'none'))))
    return st,';'.join(q)
assert all(status(r[0])==r[3:5] for r in rows)   # same rule as the table
sel=[(l.replace('Chytrid (corrected)','C. replicatum'),n) for l,n in sel]
now=[(('Nowak. JEL0078 ' if n.startswith('F8CE6C00') else 'Nowak. JEL0407 ')+n.split('|')[1].split('/')[0],n) for n in ex]
nc=sum(n.startswith('Cladochytrium') for _,n in sel); sel=sel[:nc]+now+sel[nc:]
for l,n in now: print(l,n,*status(n))
grp={'A':'AVLIMC','F':'FWY','P':'STNQ','K':'KRH','E':'DE','G':'GP'}
colr={'A':'#c6dbef','F':'#fdae6b','P':'#c7e9c0','K':'#fb9a99','E':'#d4a1e0','G':'#e6e6a0'}
def cc(ch):
    for k,v in grp.items():
        if ch in v: return colr[k]
    return 'white'
nr=len(sel); fig=plt.figure(figsize=(21,0.34*nr+3.2)); ax=fig.add_axes([0.11,0.06,0.80,0.74])
for r,(lab,n) in enumerate(sel):
    for c in range(ncol):
        ch=char[n][c]
        ax.add_patch(Rectangle((c,nr-1-r),1,1,facecolor=cc(ch),edgecolor='white',lw=0.3))
        if ch!='-': ax.text(c+0.5,nr-1-r+0.5,ch,ha='center',va='center',fontsize=6.3,family='monospace')
ax.set_xlim(0,ncol); ax.set_ylim(0,nr); ax.set_yticks([nr-1-r+0.5 for r in range(nr)]); ax.set_yticklabels([l for l,_ in sel],fontsize=7.5)
for t,(l,n) in zip(ax.get_yticklabels(),sel):
    if n.startswith(('Cladochytrium','F8CE6C00','F58B3FB2')): t.set_color('#D55E00'); t.set_fontweight('bold')
ax.set_xticks(range(0,ncol,10)); ax.set_xticklabels([str(c+1) for c in range(0,ncol,10)],fontsize=7); ax.set_xlabel('Gll profile match column')
for s in ('top','right'): ax.spines[s].set_visible(False)
# separators
for i in range(1,nr):
    if sel[i][1].split('|')[0].split('_dom')[0][:12]!=sel[i-1][1].split('|')[0].split('_dom')[0][:12]: ax.axhline(nr-i,color='k',lw=0.8)
# motif highlights: outline boxes on columns
for c in (ffc,ffc+1): ax.add_patch(Rectangle((c,0),1,nr,fill=False,edgecolor='#cc0000',lw=1.2))
for c in qcols:
    for off in (0,2): ax.add_patch(Rectangle((c+off,0),1,nr,fill=False,edgecolor='#0044cc',lw=1.2))
# conservation + annotation tracks on top
ax2=fig.add_axes([0.11,0.81,0.80,0.07],sharex=ax); ax2.bar(np.arange(ncol)+0.5,cons,width=0.9,color='#555555'); ax2.set_ylim(0,1); ax2.set_ylabel('identity\n(top residue)',fontsize=7); ax2.tick_params(labelbottom=False,labelsize=7)
for s in ('top','right'): ax2.spines[s].set_visible(False)
ax3=fig.add_axes([0.11,0.885,0.80,0.07],sharex=ax); ax3.set_ylim(0,1); ax3.axis('off')
ax3.add_patch(Rectangle((ffc,0.25),2,0.6,facecolor='#ffd6d6',edgecolor='#cc0000')); ax3.text(ffc+1,0.55,'FF',ha='center',va='center',fontsize=8,color='#cc0000',fontweight='bold')
for c in qcols:
    ax3.add_patch(Rectangle((c,0.25),3,0.6,facecolor='#d6e4ff',edgecolor='#0044cc')); ax3.text(c+1.5,0.55,'Q x W',ha='center',va='center',fontsize=8,color='#0044cc',fontweight='bold')
# right-hand status
ax.set_clip_on(False)
for r,(lab,n) in enumerate(sel):
    fs,qs=status(n)
    ax.text(ncol+1,nr-1-r+0.5,f'FF:{fs}   QxW:{qs.replace("QxW","+").replace("none","-").replace("gap","-")}',fontsize=6.5,va='center',family='monospace')
ax.text(ncol+1,nr+0.2,'status per domain',fontsize=7,style='italic')
leg=[Patch(color=colr[k],label=l) for k,l in (('A','aliphatic / C'),('F','aromatic (FWY)'),('P','polar (STNQ)'),('K','basic (KRH)'),('E','acidic (DE)'),('G','G / P'))]
fig.legend(handles=leg,loc='lower center',ncol=6,fontsize=8,frameon=False)
fig.suptitle('Figure 7. Gll domains of the Cladochytrium replicatum, Nowakowskiella (2 genomes), Mucor lusitanicus and Entomortierella parvispora gellins, aligned to the Gll profile (hmmalign, match columns)',fontsize=10,x=0.01,ha='left')
fig.savefig('figures/out/fig7_gll_alignment.png',dpi=140); fig.savefig('figures/out/fig7_gll_alignment.pdf'); plt.close(fig)
print('rows in Fig 7:',nr)

# ---------------- Fig 6: architecture with motif icons (corrected chytrid numbering)
from matplotlib.patches import Polygon
Lc=len(str(next(SeqIO.parse('corrected_fold/Crep_corrected.faa','fasta')).seq)); Lm=5174
prot={'Mucor lusitanicus CBS 277.49  F750FE6D_010098-T1 (%d aa)'%Lm:('Mucor_lusitanicus_010098|',Lm,(4935,5131)),
      'Cladochytrium replicatum JEL 714  F3B19FD7_013580-T1, corrected (%d aa)'%Lc:('Cladochytrium_replicatum|',Lc,(4708,4928))}
# HAD structural sites: window position in the last 300 aa, from had_propagate (chytrid 50,53,163,192,221,253; Mucor 69,73,149,186,216,248)
hadsite={'Mucor_lusitanicus_010098|':[69,73,149,186,216,248],'Cladochytrium_replicatum|':[50,53,163,192,221,253]}
hadlab=['I D','I T/S','N124','K154','D183','S223']
fig,axs=plt.subplots(2,1,figsize=(13,5.6),sharex=True)
for ax,(title,(pre,L,had)) in zip(axs,prot.items()):
    ax.add_patch(Rectangle((0,-0.08),L,0.16,color='#bbbbbb',zorder=1))
    for n in ids:
        if not n.startswith(pre) or meta[n]['phylum']=='outgroup': continue
        a,b=coords(n); lab='dX' if 'dX' in n else 'd'+meta[n]['idx'] if pre.startswith('Clad') else 'G'+meta[n]['idx']
        ax.add_patch(Rectangle((a,-0.35),b-a,0.7,color='#0072B2',zorder=2)); ax.text((a+b)/2,0.95,lab,ha='center',fontsize=7)
        rr=[x for x in rows if x[0]==n][0]
        # FF icon (red diamond; open = F. only; absent = none/gap) on the domain at its FF position
        k=idx[n][ffc]
        if rr[3]=='FF' and k: 
            x=pcoord(n,k); ax.add_patch(Polygon([[x-35,-0.55],[x,-0.35],[x+35,-0.55],[x,-0.75]],closed=True,facecolor='#cc0000',edgecolor='#cc0000',zorder=4))
        elif rr[3] in('F.','.F') and k:
            x=pcoord(n,k); ax.add_patch(Polygon([[x-35,-0.55],[x,-0.35],[x+35,-0.55],[x,-0.75]],closed=True,facecolor='white',edgecolor='#cc0000',lw=1.2,zorder=4))
        # QxW icons (blue triangles up): filled = Q and W both present, open = only one
        for c,st_ in zip(qcols,rr[4].split(';')):
            k=idx[n][c]
            if not k or st_ in('none','gap'): continue
            x=pcoord(n,k); full_=st_=='QxW'
            ax.add_patch(Polygon([[x-30,0.4],[x+30,0.4],[x,0.68]],closed=True,facecolor='#0044cc' if full_ else 'white',edgecolor='#0044cc',lw=1.0,zorder=4))
    a,b=had; ax.add_patch(Rectangle((a,-0.35),b-a,0.7,color='#D55E00',zorder=2)); ax.text((a+b)/2,0.95,'HAD',ha='center',fontsize=8,color='#D55E00')
    for s,lb in zip(hadsite[pre],hadlab):
        x=L-300+s; ax.add_patch(Rectangle((x-12,-0.95),24,0.45,color='#7a1fa2',zorder=5))
    ax.text(L-300+hadsite[pre][0],-1.15,'HAD sites (6)',ha='center',fontsize=6.5,color='#7a1fa2',va='top')
    ax.set_xlim(-50,5300); ax.set_ylim(-1.5,1.4); ax.set_yticks([]); ax.set_title(title,loc='left',fontsize=9)
    for s in ('top','right','left'): ax.spines[s].set_visible(False)
axs[1].set_xlabel('residue')
hl=[Line2D([],[],marker='D',ls='',color='#cc0000',label='FF at the Nguyen et al. site, GllA-1 F124/F125 (open: only one F)'),
    Line2D([],[],marker='^',ls='',color='#0044cc',label='Q-x-W (filled: both; open: one)'),
    Patch(color='#0072B2',label='Gll domain'),Patch(color='#D55E00',label='HAD-like domain'),Patch(color='#7a1fa2',label='HAD structure-mapped site')]
fig.legend(handles=hl,loc='lower center',ncol=5,fontsize=8,frameon=False)
fig.tight_layout(rect=(0,0.06,1,1)); fig.savefig('figures/out/fig6_architecture_motifs.png',dpi=150); fig.savefig('figures/out/fig6_architecture_motifs.pdf'); plt.close(fig)

# ---------------- Fig 8: HAD sites across tails
tm=[l.rstrip('\n').split('\t') for l in open('had_motifs/tail_motifs.tsv')]; hd=tm[0]; tm=tm[1:]
sites=['I Asp (8)','I Thr/Ser (12)','N124','K154','D183 (IV)','S223']
ref=['D','T','N','K','D','S']; keep=[0,1,4,5]   # sites that share an alignment column between chytrid and Mucor
order=sorted(tm,key=lambda r:({'Chyt':0,'Muco':1,'Mort':2}[r[1]],r[2]))
fig,ax=plt.subplots(figsize=(6.5,0.22*len(order)+1.6))
for r,row in enumerate(order):
    for j,s in enumerate(keep):
        ch=row[3+s]; ok=(ch in ('D',) and s==0) or (ch in 'TS' and s==1) or (ch=='D' and s==4) or (ch in 'S' and s==5)
        ax.add_patch(Rectangle((j,len(order)-1-r),1,1,facecolor='#2b8a3e' if ok else ('#eeeeee' if ch=='-' else '#f4b6b6'),edgecolor='white'))
        ax.text(j+0.5,len(order)-1-r+0.5,ch,ha='center',va='center',fontsize=7,family='monospace')
ax.set_xlim(0,len(keep)); ax.set_ylim(0,len(order)); ax.set_xticks([j+0.5 for j in range(len(keep))]); ax.set_xticklabels([f'{sites[s]}\nreference {ref[s]}' for s in keep],fontsize=7)
ax.set_yticks([len(order)-1-r+0.5 for r in range(len(order))]); ax.set_yticklabels([f'{r[2]} ({r[1]})' for r in order],fontsize=6)
for t,row in zip(ax.get_yticklabels(),order):
    if row[1]=='Chyt': t.set_color('#D55E00'); t.set_fontweight('bold')
ax.xaxis.tick_top()
for s in ('top','right','left','bottom'): ax.spines[s].set_visible(False)
fig.legend(handles=[Patch(color='#2b8a3e',label='matches the 8WBK reference residue'),Patch(color='#f4b6b6',label='differs'),Patch(color='#eeeeee',label='gap')],loc='lower center',ncol=3,fontsize=7,frameon=False)
fig.tight_layout(rect=(0,0.04,1,1)); fig.savefig('figures/out/fig8_had_sites.png',dpi=150); fig.savefig('figures/out/fig8_had_sites.pdf'); plt.close(fig)
print('figs 6 and 8 written')
