#!/usr/bin/env python3
"""Calibrate and apply the window score of scan_windows.py.
Window = 150 aa, start s (0-based), covers residues s+1..s+150; score = max cosine to 917 reference Gll domains from other genera.
Calibration: the 87 known gellins ('calib'). A true Gll domain is 'recovered' by its best window overlapping it by >= 75 aa.
Threshold = 5th percentile of the best-window score over true Gll domains (about 95% recall by construction).
Linker control = calib windows with no overlap (>= 1 aa) with any Gll domain and >= 300 aa from the last domain end.
Candidate = scan protein with >= 3 separated windows (starts >= 150 apart) at or above the threshold.
Known = Gll >= 3 domains (hmmsearch i-E <= 1e-3) or phmmer family hit E <= 1e-10 at >= 2000 aa."""
import pandas as pd, numpy as np, glob, csv, collections
R='/bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi/analysis/gellin_structure/all_ZZF/'
w=pd.concat([pd.read_csv(f,sep='\t',header=None,names=['pk','s','score']) for f in sorted(glob.glob('out/shard_*.tsv'))],ignore_index=True)
w[['protein','kind']]=w['pk'].str.split('|',expand=True); w=w.drop(columns='pk')
dom=pd.read_csv(R+'gll_bfd_wide/gll_domains_all.tsv',sep='\t',header=None,names=['protein','aa','cE','iE','score','hf','ht','af','at'])
dom=dom[dom.iE<=1e-3]
cal=w[w.kind=='calib']; calp=set(cal.protein)
# true-domain recovery
best=[]
cw={p:g for p,g in cal.groupby('protein')}
for p,g in dom[dom.protein.isin(calp)].groupby('protein'):
    gs=cw[p].s.values; sc=cw[p].score.values
    for a,b in zip(g.af,g['at']):
        ov=np.minimum(gs+150,b)-np.maximum(gs+1,a)+1
        m=ov>=75
        best.append(sc[m].max() if m.any() else np.nan)
best=np.array(best); print('true Gll domains in the 87 calibration proteins:',len(best),'| with an overlapping window:',int((~np.isnan(best)).sum()))
b=best[~np.isnan(best)]; thr=float(np.percentile(b,5))
print(f'best-window score of true domains: median {np.median(b):.4f}, 5th pct {thr:.4f}, 1st pct {np.percentile(b,1):.4f}; threshold = {thr:.4f}')
# linker control windows in calib
lk=[]
dd=dom[dom.protein.isin(calp)]
for p,g in dd.groupby('protein'):
    last=g['at'].max(); gg=cw[p]
    for s,sc in zip(gg.s.values,gg.score.values):
        if s+1>last+300 and all((s+150<a or s+1>b2) for a,b2 in zip(g.af,g['at'])): lk.append(sc)
lk=np.array(lk); print(f'linker control windows (calib, >=300 aa past the last Gll domain): n={len(lk)}, median {np.median(lk):.4f}, 99th pct {np.percentile(lk,99):.4f}, max {lk.max():.4f}; above threshold: {(lk>=thr).sum()} ({(lk>=thr).mean():.4f})')
# scan
sc=w[w.kind=='scan']
def nsep(g):
    s=np.sort(g.s.values[g.score.values>=thr]); n=0; last=-10**9
    for x in s:
        if x-last>=150: n+=1; last=x
    return n
cnt=sc.groupby('protein').apply(nsep)
tot=sc.groupby('protein').size()
print(f'\nscan proteins: {len(cnt)}; windows at/above threshold: {(sc.score>=thr).sum()} of {len(sc)} ({(sc.score>=thr).mean():.5f})')
print('proteins by number of separated windows >= threshold:',{k:int((cnt==k).sum()) for k in range(0,6)},'; >=6:',int((cnt>=6).sum()))
# metadata
meta={}
for l in open('scan_genomes.tsv'):
    f=l.rstrip('\n').split('\t')
    if f[0]!='LOCUSTAG': meta[f[0]]=(f[1],f[2])
g3=pd.read_csv(R+'gll_bfd_wide/gll_proteins_annot.tsv',sep='\t').set_index('protein_id')
ph=pd.read_csv(R+'phmmer_hits_annot.tsv',sep='\t'); print('phmmer columns:',list(ph.columns)[:12])
cnt.to_csv('scan_protein_counts.tsv',sep='\t',header=['n_sep_windows_ge_thr'])
res=pd.DataFrame({'n_sep':cnt,'n_win':tot}); res['locus']=res.index.str.split('_').str[0]
res['subphylum']=res.locus.map(lambda x:meta.get(x,('?','?'))[0]); res['genus']=res.locus.map(lambda x:meta.get(x,('?','?'))[1])
res['max_score']=sc.groupby('protein').score.max(); res['aa']=(tot+1)*75+75   # approximate length from window count
res['n_gll']=[int(g3.loc[p,'n_gll_1e3']) if p in g3.index else 0 for p in res.index]
res.to_csv('scan_protein_summary.tsv',sep='\t')
print('\nscan proteins with >=3 separated windows, by subphylum:')
c3=res[res.n_sep>=3]; print(c3.groupby('subphylum').size().sort_values(ascending=False).to_string())
print('\nof these, with Gll >=3 hmmsearch domains already:',int((c3.n_gll>=3).sum()),'; with 1-2 Gll domains:',int(((c3.n_gll>=1)&(c3.n_gll<3)).sum()),'; with none:',int((c3.n_gll==0).sum()))
