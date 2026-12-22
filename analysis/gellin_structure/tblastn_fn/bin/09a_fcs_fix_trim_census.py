import gzip,os,csv,sys,collections
from multiprocessing import Pool
R='/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs'; C=R+'/input_clean_genomes/clean'
def one(f):
    a=f.split('.purge.fcs_gx-taxonomy')[0].split('.fcs_gx_report')[0]; d=collections.defaultdict(lambda:[0,0,set()]); ex=0; hd=''
    try:
        for l in gzip.open(C+'/'+f,'rt'):
            if l[0]=='#': 
                hd=hd or l; continue
            x=l.rstrip('\n').split('\t'); s,b,e,n,act=x[0],int(x[1]),int(x[2]),int(x[3]),x[4]
            if act in('FIX','TRIM'): d[s][0]=n; d[s][1]+=e-b+1; d[s][2].add(act)
            elif act=='EXCLUDE': ex+=n
    except Exception as err: return (a,'ERR '+repr(err)[:80])
    i=hd.find('"asserted-div": "'); div=hd[i+17:hd.find('"',i+17)] if i>0 else ''
    return (a,div,{s:(v[0],v[1],'/'.join(sorted(v[2]))) for s,v in d.items()},ex)
if __name__=='__main__':
    F=[f for f in os.listdir(C) if 'fcs_gx' in f]
    with Pool(8) as p: res=p.map(one,F,chunksize=200)
    err=[r for r in res if len(r)==2]; res=[r for r in res if len(r)>2]
    print('reports',len(F),'errors',len(err),err[:2])
    S={r['ASMID']:r for r in csv.DictReader(open(R+'/samples.csv'))}
    o=open(os.environ['SCRATCH']+'/ep/fixtrim.tsv','w'); o.write('ASMID\tLOCUSTAG\tPHYLUM\tSPECIES\tfix_trim_contigs\tfix_trim_contig_bp\tflagged_bp\tlargest_contig_bp\n'); rows=[]
    for a,div,d,ex in res:
        if d:
            s=S.get(a,{}); rows.append((a,s.get('LOCUSTAG',''),s.get('PHYLUM',''),s.get('SPECIES',''),len(d),sum(v[0] for v in d.values()),sum(v[1] for v in d.values()),max(v[0] for v in d.values())))
    rows.sort(key=lambda r:-r[5]); [o.write('\t'.join(map(str,r))+'\n') for r in rows]; o.close()
    cur=[r for r in rows if r[0] in S]
    print('genomes with FIX/TRIM',len(rows),'in samples.csv',len(cur),'contig bp',sum(r[5] for r in cur),'flagged bp',sum(r[6] for r in cur))
    for t in (1e5,1e6,5e6,1e7): print('>=',t,sum(r[5]>=t for r in cur))
    for r in cur[:15]: print(*r,sep='|')
    nf=[(a,div,ex,S[a]['PHYLUM'],S[a]['SPECIES']) for a,div,d,ex in res if a in S and div and not div.startswith('fung')]
    print('asserted-div not fungal',len(nf),collections.Counter(x[1] for x in nf).most_common(8)); 
    for x in sorted(nf,key=lambda x:-x[2])[:12]: print(*x,sep='|')
