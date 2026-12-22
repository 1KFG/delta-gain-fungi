#!/usr/bin/python3.12
"""Figure 8: residues at four reference HAD sites across the gellin tails (had_motifs/tail_motifs.tsv).
Run from analysis/gellin_structure. Split out of motif_figs.py so it can run without the Fig 6-7 inputs.
Table: bin/had_propagate.py (43 tails) then bin/had_add_tails.py (adds the two Nowakowskiella tails)."""
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle,Patch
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
ax.set_yticks([len(order)-1-r+0.5 for r in range(len(order))]); NOHAD={'F8CE6C00_006403-T1','F58B3FB2_008053-T1'}   # last 300 aa has no HAD-like structure match (all_ZZF/had_structure/had_window_scores.tsv: Tlast TM-score 0.02-0.03)
def ylab(r):
    if r[1]=='Chyt': return f'{r[2]} {r[0].split("_")[1] if r[0].startswith("F") else "013580"}'+(' *' if r[0] in NOHAD else '')+' (Chyt)'
    return f'{r[2]} ({r[1]})'
ax.set_yticklabels([ylab(r) for r in order],fontsize=6)
for t,row in zip(ax.get_yticklabels(),order):
    if row[1]=='Chyt': t.set_color('#D55E00'); t.set_fontweight('bold')
ax.xaxis.tick_top()
for s in ('top','right','left','bottom'): ax.spines[s].set_visible(False)
fig.legend(handles=[Patch(color='#2b8a3e',label='matches the 8WBK reference residue'),Patch(color='#f4b6b6',label='differs'),Patch(color='#eeeeee',label='gap')],loc='lower center',ncol=3,fontsize=7,frameon=False)
fig.text(0.01,0.045,'* Nowakowskiella tail: no HAD-like structure match (TM-score 0.02-0.03), so these residues are not HAD sites.',fontsize=6,ha='left')
fig.tight_layout(rect=(0,0.06,1,1)); fig.savefig('figures/out/fig8_had_sites.png',dpi=150); fig.savefig('figures/out/fig8_had_sites.pdf'); plt.close(fig)
print('figs 6 and 8 written')
