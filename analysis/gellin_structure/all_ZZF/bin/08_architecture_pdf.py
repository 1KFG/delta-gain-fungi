#!/usr/bin/env python3
"""Whole-protein diagrams of the 87 alignment proteins, one panel per genus, several panels per PDF page.
Per protein: backbone (length), Gll domain boxes labelled d1..dN (hmmsearch i-E<=1e-3), di-phenylalanine call on each box
(red filled circle = F-F, orange = other di-aromatic, open circle = no residue at the motif columns on d1/d2 ('deleted'), none otherwise),
HAD-like box (green) from the Foldseek alignment to HAD references in the best C-terminal window; hatched outline at the last 300 aa when no HAD-like hit.
Inputs: domain_alignment/{diphe_scores.tsv,tree/domain_index.tsv}, had_structure/{had_window_scores.tsv,fs_refs_coords.tsv,windows.tsv}, alignment/selected.tsv."""
import csv, collections
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from matplotlib.backends.backend_pdf import PdfPages
R='/bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi/analysis/gellin_structure/all_ZZF/'
rd=lambda f:list(csv.DictReader(open(f),delimiter='\t'))
sel={r['protein_id'].replace('-T1',''):r for r in rd(R+'alignment/selected.tsv')}
dom=collections.defaultdict(list)
for r in rd(R+'domain_alignment/diphe_scores.tsv'): dom[r['protein_id']].append(r)
meta={}
for r in rd(R+'had_structure/windows.tsv'):
    if r['kind'] in ('Tlast','T8'): meta[r['window']]=(int(r['start']),int(r['protein_len']))
sc=collections.defaultdict(dict)
for r in rd(R+'had_structure/had_window_scores.tsv'): sc[r['protein']][r['window']]=float(r['ref_qtm'])
coord=collections.defaultdict(list)
for l in open(R+'had_structure/fs_refs_coords.tsv'):
    p=l.rstrip('\n').split('\t'); coord[p[0]].append((float(p[3]),int(p[4]),int(p[5])))
def had(prot):
    best=None
    for k in ('Tlast','T8'):
        w=f'{prot}-T1__{k}'
        if w in meta and coord.get(w):
            q,a,b=max(coord[w])
            if q>=0.5 and (best is None or q>best[0]): best=(q,meta[w][0]+a-1,meta[w][0]+b-1)
    return best
colors=['#1f77b4','#ff7f0e','#9467bd','#d62728','#8c564b','#e377c2','#17becf','#bcbd22','#7f7f7f','#aec7e8']   # no green: green is the HAD box
prots={}
for p,rows in dom.items():
    prot=rows[0]['taxon']; s=sel.get(p)
    if s: genus,L=s['GENUS'],int(s['aa'])
    else: genus,L=prot.split('_')[2],None
    prots[p]=(genus,prot,rows,L)
# protein length from windows table
plen={}
for r in rd(R+'had_structure/windows.tsv'): plen[r['protein'].replace('-T1','')]=int(r['protein_len'])
bygenus=collections.defaultdict(list)
for p,(g,t,rows,L) in prots.items(): bygenus[g].append((p,t,rows,plen.get(p,L)))
order=sorted(bygenus,key=lambda g:(sel[bygenus[g][0][0]]['SUBPHYLUM'] if bygenus[g][0][0] in sel else 'Chytridiomycotina',g))
PER=6
with PdfPages(R+'figures/gellin_architecture_by_genus.pdf') as pdf:
    for pg in range(0,len(order),PER):
        gs=order[pg:pg+PER]
        maxL=max(x[3] for g in gs for x in bygenus[g])*1.02
        heights=[max(1,len(bygenus[g]))+0.9 for g in gs]
        fig,axs=plt.subplots(len(gs),1,figsize=(11,8.3),gridspec_kw={'height_ratios':heights},squeeze=False)
        for ax,g in zip(axs[:,0],gs):
            items=sorted(bygenus[g]); sub=sel[items[0][0]]['SUBPHYLUM'] if items[0][0] in sel else 'Chytridiomycotina'
            for y,(p,t,rows,L) in enumerate(items):
                yy=len(items)-1-y
                ax.plot([0,L],[yy,yy],color='0.55',lw=1.2,zorder=1)
                for r in sorted(rows,key=lambda r:int(r['domain_n'])):
                    a,b=int(r['from']),int(r['to']); n=int(r['domain_n'])
                    ax.add_patch(Rectangle((a,yy-0.28),b-a+1,0.56,fc=colors[(n-1)%10],ec='k',lw=0.3,zorder=2))
                    if b-a>30: pass
                    c=r['call']; x=(a+b)/2
                    if c=='FF': ax.plot(x,yy+0.46,'o',ms=3.6,color='red',zorder=4)
                    elif c=='di-aromatic': ax.plot(x,yy+0.46,'o',ms=3.6,color='orange',zorder=4)
                    elif c=='deleted' and n<=2: ax.plot(x,yy+0.46,'o',ms=3.6,mfc='white',mec='k',mew=0.5,zorder=4)
                h=had(p)
                if h: ax.add_patch(Rectangle((h[1],yy-0.28),h[2]-h[1]+1,0.56,fc='#2ca02c',ec='k',lw=1.0,zorder=2))
                else: ax.add_patch(Rectangle((L-300,yy-0.28),300,0.56,fc='none',ec='0.4',hatch='////',lw=0.4,zorder=2))
                ax.text(maxL*1.01,yy,f'{t.split("_",2)[2].replace("_"," ")}  {p}  {L} aa  {len(rows)} Gll',fontsize=5.5,va='center')
            ax.set_xlim(0,maxL*1.0); ax.set_ylim(-0.6,len(items)-0.2); ax.set_yticks([])
            ax.set_ylabel(f'{g}\n{sub[:9]}',rotation=0,ha='right',va='center',fontsize=7)
            for s in ('top','right','left'): ax.spines[s].set_visible(False)
            ax.tick_params(labelsize=6)
        axs[-1,0].set_xlabel('residue',fontsize=7)
        from matplotlib.patches import Patch
        fig.legend(handles=[Patch(fc=colors[i],ec='k',lw=0.3,label=f'd{i+1}') for i in range(10)]+[Patch(fc='#2ca02c',ec='k',label='HAD-like'),Patch(fc='none',ec='0.4',hatch='////',label='no HAD-like hit')],loc='lower center',ncol=12,fontsize=6,frameon=False,bbox_to_anchor=(0.4,0.012))
        fig.suptitle('Gellin-like proteins: Gll domains (boxes d1, d2, ...), di-phenylalanine call (circles) and C-terminal HAD-like domain (green)',fontsize=8,y=0.995)
        fig.text(0.01,0.003,'Circles: red = F-F at match columns 113-114; orange = other di-aromatic; open = no residue there on d1/d2. HAD box: Foldseek alignment to 8wbk/1zrm/3qnm (TM>=0.5); hatched = last 300 aa, no HAD-like hit (not proof of absence).',fontsize=5.5)
        plt.tight_layout(rect=(0,0.04,0.80,0.985)); pdf.savefig(fig); plt.close(fig)
print('genera',len(order),'pages',(len(order)+PER-1)//PER)
