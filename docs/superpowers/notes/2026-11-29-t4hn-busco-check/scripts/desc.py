import pandas as pd, numpy as np, re, sys, glob
R='/bigdata/stajichlab/shared/projects/BFD/'
GL=R+'DeltaGain_Fungi_wt_gainloss_mm/analysis/pathway_census/results/gainloss/'
calls=pd.read_csv(GL+'melanin_dhn/calls.tsv',sep='\t')
reps=pd.read_csv(R+'BFD_dashboard/atlas_data/phylo/genus_representatives.tsv',sep='\t')
# protein busco
rows=[]
for lt in reps.LOCUSTAG:
    f=glob.glob(R+f'Fungi_BFD_runs/results/genome_stats/BUSCO_protein/*/{lt}.BUSCO_summary.fungi_odb12.txt')
    if not f: rows.append((lt,np.nan,np.nan,np.nan)); continue
    t=open(f[0]).read(); m=re.search(r'C:([\d.]+)%\[S:([\d.]+)%,D:([\d.]+)%\]',t)
    rows.append((lt,float(m[1]),float(m[2]),float(m[3])) if m else (lt,np.nan,np.nan,np.nan))
p=pd.DataFrame(rows,columns=['locustag','prot_complete','prot_single','prot_dup'])
d=calls.merge(reps[['LOCUSTAG','busco_complete']].rename(columns={'LOCUSTAG':'locustag','busco_complete':'genome_complete'}),on='locustag',how='left').merge(p,on='locustag',how='left')
d.to_csv('tips_busco.tsv',sep='\t',index=False)
print(len(d), d.searched.value_counts().to_dict(), d.genome_complete.isna().sum(), d.prot_complete.isna().sum())
