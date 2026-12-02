import pandas as pd, numpy as np, re
d=pd.read_csv('tips_busco.tsv',sep='\t'); 
steps=['thn_synthase','hexaketide_pks','heptaketide_pks','ayg1','t4hn_reductase','t3hn_reductase','scytalone_dehydratase','laccase_abr2','mco_abr1']
print(len(d),d.searched.value_counts().to_dict(),'no genome busco',d.genome_complete.isna().sum(),'no prot busco',d.prot_complete.isna().sum())
t=open('/bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi_wt_gainloss_mm/analysis/pathway_census/results/gainloss/tree.noMicrosporidia.nwk').read()
tips=set(re.findall(r'[(,]\s*([A-Za-z0-9_]+):',t))
d=d[(d.searched==1)&d.locustag.isin(tips)].copy()
print('tips with data',len(d), 'NA step values', d[steps].isna().sum().sum())
D=d[steps].astype(float); d['n_present']=D.sum(axis=1)
out=[]
def q(x):
    x=x.dropna(); 
    return dict(n=len(x),n_missing=0,median=x.median(),q1=x.quantile(.25),q3=x.quantile(.75),lt80=(x<80).mean(),lt90=(x<90).mean(),n_lt80=(x<80).sum(),n_lt90=(x<90).sum())
for m in ['genome_complete','prot_complete']:
  for X in ['t4hn_reductase','thn_synthase','ayg1','laccase_abr2','mco_abr1']:
    oth=[s for s in steps if s!=X]
    grp={'present':d[d[X]==1],'absent_other_present':d[(d[X]==0)&(d[oth].astype(float).sum(axis=1)>=1)],'absent_none_present':d[(d[X]==0)&(d[oth].astype(float).sum(axis=1)==0)]}
    for g,x in grp.items():
        r=q(x[m]); r.update(measure=m,step=X,group=g,n_tips=len(x),n_missing=int(x[m].isna().sum())); out.append(r)
o=pd.DataFrame(out)[['measure','step','group','n_tips','n_missing','n','median','q1','q3','n_lt80','lt80','n_lt90','lt90']]
o.to_csv('busco_by_group.tsv',sep='\t',index=False,float_format='%.3f')
print(o.round(3).to_string())
print(d[['genome_complete','prot_complete']].describe())
print(d[['genome_complete','prot_complete']].corr(method='spearman'))
