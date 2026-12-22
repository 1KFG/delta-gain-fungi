import gzip,os,csv,collections,subprocess
from multiprocessing import Pool
R='/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs'; C=R+'/input_clean_genomes/clean'; S0=os.environ['SCRATCH']+'/ep/'  # fixtrim.tsv from 09a_fcs_fix_trim_census.py
OUT='/bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi_wt_gellin_tblastn/analysis/gellin_structure/tblastn_fn/fix_trim_dropped_contigs.tsv'
def rep(a):
    for s in ('.fcs_gx_report.txt.gz','.purge.fcs_gx-taxonomy.tsv.gz'):
        if os.path.exists(f'{C}/{a}{s}'): return f'{C}/{a}{s}'
def one(r):
    a=r['ASMID']; f=f'{R}/input_clean_genomes/{a}.fa.gz'
    if not os.path.exists(f): return [('noclean',a)]
    names=set(x.split()[0][1:] for x in subprocess.run(f"zcat '{f}' | grep '^>'",shell=True,capture_output=True,text=True).stdout.splitlines())
    d=collections.defaultdict(lambda:[0,0,set(),set()]); ex=set()
    for l in gzip.open(rep(a),'rt'):
        if l[0]=='#': continue
        x=l.rstrip('\n').split('\t')
        if x[4]=='EXCLUDE': ex.add(x[0])
        elif x[4] in('FIX','TRIM'): v=d[x[0]]; v[0]=int(x[3]); v[1]+=int(x[2])-int(x[1])+1; v[2].add(x[4]); v[3].add(x[7])
    return [(a,r['LOCUSTAG'],r['PHYLUM'],r['SPECIES'],s,v[0],v[1],'/'.join(sorted(v[2])),'; '.join(sorted(v[3])),int(s in names)) for s,v in d.items() if s not in ex]
if __name__=='__main__':
    rows=list(csv.DictReader(open(S0+'fixtrim.tsv'),delimiter='\t')); S={r['ASMID'] for r in csv.DictReader(open(R+'/samples.csv'))}
    with Pool(8) as p: res=[x for y in p.map(one,[r for r in rows if r['ASMID'] in S],chunksize=4) for x in y]
    print('no clean file',sum(x[0]=='noclean' for x in res)); res=[x for x in res if x[0]!='noclean']
    big=[x for x in res if x[5]>=2000]; dr=[x for x in big if not x[9]]; kp=[x for x in big if x[9]]
    print('contigs>=2kb flagged',len(big),'dropped',len(dr),'kept',len(kp),'genomes kept',len({x[0] for x in kp}))
    g=collections.Counter(); 
    for x in dr: g[(x[0],x[1],x[2],x[3])]+=x[5]
    print('genomes affected',len(g),'dropped bp',sum(g.values()),'flagged bp in them',sum(x[6] for x in dr)); print('unflagged bp lost',sum(x[5]-x[6] for x in dr))
    for t in (1e5,1e6,5e6,1e7): print('>=',t,sum(v>=t for v in g.values()))
    for k,v in g.most_common(14): print(*k,v,sep='|')
    with open(OUT,'w') as o:
        o.write('ASMID\tLOCUSTAG\tPHYLUM\tSPECIES\tcontig\tcontig_bp\tflagged_bp\tactions\ttop_taxa\n')
        for x in sorted(dr,key=lambda x:-x[5]): o.write('\t'.join(map(str,x[:9]))+'\n')
