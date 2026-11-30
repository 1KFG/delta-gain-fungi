import pandas as pd, numpy as np
from scipy.stats import mannwhitneyu
d=pd.read_csv('tips_busco.tsv',sep='\t'); e=pd.read_csv('tip_events.tsv',sep='\t')
d=d.merge(e,on='locustag'); print(len(d))
steps=['thn_synthase','hexaketide_pks','heptaketide_pks','ayg1','t4hn_reductase','t3hn_reductase','scytalone_dehydratase','laccase_abr2','mco_abr1']
co=['thn_synthase','ayg1','laccase_abr2','mco_abr1']
def q(x):
    x=x.dropna(); return pd.Series(dict(n=len(x),median=x.median(),q1=x.quantile(.25),q3=x.quantile(.75),n_lt80=(x<80).sum(),pct_lt80=100*(x<80).mean(),n_lt90=(x<90).sum(),pct_lt90=100*(x<90).mean()))
d['oth_present']=d[[s for s in steps if s!='t4hn_reductase']].sum(axis=1)
grps={'t4hn_present':d.t4hn_reductase==1,
 't4hn_absent_other_present':(d.t4hn_reductase==0)&(d.oth_present>=1),
 't4hn_tip_loss_event':d.t4hn_reductase_event=='loss',
 't4hn_tip_loss_and_cost_tip_loss':(d.t4hn_reductase_event=='loss')&(d[[s+'_event' for s in co]]=='loss').any(axis=1),
 't4hn_tip_loss_no_cost_tip_loss':(d.t4hn_reductase_event=='loss')&~(d[[s+'_event' for s in co]]=='loss').any(axis=1)}
rows=[]
for m in ['genome_complete','prot_complete']:
  for g,msk in grps.items():
    r=q(d.loc[msk,m]); r['measure']=m; r['group']=g; r['n_tips']=int(msk.sum()); r['n_no_value']=int(d.loc[msk,m].isna().sum()); rows.append(r)
o=pd.DataFrame(rows)[['measure','group','n_tips','n_no_value','n','median','q1','q3','n_lt80','pct_lt80','n_lt90','pct_lt90']]
o.to_csv('busco_event_groups.tsv',sep='\t',index=False,float_format='%.2f'); print(o.round(2).to_string())
for m in ['genome_complete','prot_complete']:
    a=d.loc[grps['t4hn_present'],m].dropna(); b=d.loc[grps['t4hn_absent_other_present'],m].dropna(); c=d.loc[grps['t4hn_tip_loss_event'],m].dropna()
    print(m,'MWU present vs absent_other_present p=%.3g'%mannwhitneyu(a,b).pvalue,' present vs tip-loss p=%.3g'%mannwhitneyu(a,c).pvalue)
# class mix
print(d.loc[grps['t4hn_absent_other_present']].CLASS.value_counts().head(8).to_dict())
print(d.loc[grps['t4hn_present']].CLASS.value_counts().head(8).to_dict())
# within class
rows=[]
for c,x in d.groupby('CLASS'):
    p=x[x.t4hn_reductase==1].genome_complete; a=x[(x.t4hn_reductase==0)&(x.oth_present>=1)].genome_complete
    if len(p)>=5 and len(a)>=5: rows.append(dict(CLASS=c,n_present=len(p),med_present=p.median(),n_absent_oth=len(a),med_absent_oth=a.median(),mwu_p=mannwhitneyu(p,a).pvalue))
w=pd.DataFrame(rows); w.to_csv('busco_within_class.tsv',sep='\t',index=False,float_format='%.3g'); print(w.round(3).to_string())
