#!/usr/bin/python3.12
"""Build and test the Gll, domain 1 and ricin-B decoy profiles for a metagenome protein search.
Usage: 01_build_and_test.py <gellin_structure dir> <dikarya ricin targets.faa> <samples.csv> <Pfam-A dir> <swissprot fasta[.gz]> <work dir> <out dir>
Needs hmmer, mafft and mmseqs on PATH.
Held-out tests: 5 folds by genus (gellins and decoys), and training without Chytridiomycotina / without Mortierellomycotina."""
import sys,os,csv,gzip,random,re,collections,subprocess as sp
from concurrent.futures import ThreadPoolExecutor
G,DIK,SAMP,PFAM,SPROT,W,OUT=sys.argv[1:8]; os.makedirs(W,exist_ok=True); random.seed(1)
def run(c): sp.run(c,shell=True,check=True,stdout=sp.DEVNULL,stderr=sp.PIPE,executable='/bin/bash')
def rd(f):
    d=collections.OrderedDict(); n=None
    for l in (gzip.open(f,'rt') if f.endswith('.gz') else open(f)):
        if l[0]=='>': n=l[1:].split()[0]; d[n]=[]
        else: d[n].append(l.strip().replace('-','').replace('*',''))
    return {k:''.join(v) for k,v in d.items()}
def wr(f,d):
    with open(f,'w') as o:
        for n,s in d.items(): o.write(f'>{n}\n{s}\n')
Z=1e9                                       # fixed database size: E-values as in a billion-sequence search
def search(h,f,out,E=10,opt=''):
    """best domain per sequence: {name:(bits, i-Evalue, env_from, env_to, profile)}"""
    run(f'hmmsearch {opt} --cpu 1 -Z {Z:g} --domZ {Z:g} -E {E} --domE {E} --domtblout {out} {h} {f}')
    b={}
    for l in open(out):
        if l[0]=='#': continue
        x=l.split(); s=float(x[13])
        if x[0] not in b or s>b[x[0]][0]: b[x[0]]=(s,float(x[12]),int(x[19]),int(x[20]),x[3])
    return b
# ---------- gellin domains
dom=rd(G+'/all_ZZF/domain_alignment/gll_domains_87.faa')
sub={}
for r in csv.DictReader(open(SAMP)): sub[r['LOCUSTAG'].strip()]=(r['SUBPHYLUM'],r['GENUS'])
P=collections.defaultdict(list)
for n in dom: p,x=n.rsplit('/',1); P[p].append((int(x.split('-')[0]),n))
first={min(v)[1] for v in P.values()}
tax={n:sub[n[:8]] for n in dom}
print('gellin proteins',len(P),'domains',len(dom),'subphyla',dict(collections.Counter(t[0] for t in tax.values())))
# ---------- decoy domains: single Gll-like domains of Dikarya ricin-B proteins
multi={r['protein_id'] for r in csv.DictReader(open(G+'/all_ZZF/gll_bfd_wide/gll_proteins_annot.tsv'),delimiter='\t') if int(r['n_gll_1e3'])>=3}
dik={k:s for k,s in rd(DIK).items() if k not in multi}
chunks=[{} for _ in range(8)]
for i,(k,s) in enumerate(dik.items()): chunks[i%8][k]=s
def nb(i): wr(f'{W}/dik{i}.fa',chunks[i]); return search(G+'/tblastn_fn/profiles/GllWide.hmm',f'{W}/dik{i}.fa',f'{W}/dik{i}.dt',1e4)
neg={}
with ThreadPoolExecutor(8) as ex:
    for b in ex.map(nb,range(8)):
        for k,v in b.items():
            if v[1]<=1 and v[3]-v[2]>=60: neg[f'{k}/{v[2]}-{v[3]}']=dik[k][v[2]-1:v[3]]
ntax={n:sub.get(n[:8],('?','?')) for n in neg}
print('Dikarya ricin-B proteins',len(dik),'| with a Gll-like domain at i-E<=1 (Z=1e9):',len(neg),'genera',len({t[1] for t in ntax.values()}))
# ---------- Pfam trefoil-clan decoys (CL0066), same for every fold
acc=[];cur={}
for l in open(PFAM+'/Pfam-A.hmm.dat'):
    if l.startswith('#=GF ID'): cur['id']=l.split()[2]
    if l.startswith('#=GF CL') and 'CL0066' in l: acc.append(cur['id'])
open(f'{W}/tref.txt','w').write('\n'.join(acc)+'\n'); run(f'hmmfetch -f {PFAM}/Pfam-A.hmm {W}/tref.txt > {W}/trefoil.hmm')
print('Pfam trefoil-clan families used as decoys:',len(acc),' '.join(acc))
def build(tag,pos,ng):
    """profiles from training domains: GllAll, GllD1, GllRest and the decoy set"""
    for nm,s in (('GllAll',pos),('GllD1',[n for n in pos if n in first]),('GllRest',[n for n in pos if n not in first])):
        f=f'{W}/{tag}.{nm}'; wr(f+'.fa',{n:dom[n] for n in s})
        run(f'hmmalign --amino --trim {G}/tblastn_fn/profiles/GllWide.hmm {f}.fa > {f}.sto && hmmbuild --amino -n {nm} {f}.hmm {f}.sto')
    d=f'{W}/{tag}.decoy'; os.makedirs(d,exist_ok=True); wr(d+'/n.fa',{n:neg[n] for n in ng})
    run(f'cd {d} && rm -rf tmp c_* && mmseqs easy-cluster n.fa c tmp --min-seq-id 0.3 -c 0.7 --threads 2 -v 1')
    cl=collections.defaultdict(list)
    for l in open(d+'/c_cluster.tsv'): a,b=l.split(); cl[a].append(b)
    big=[v for v in sorted(cl.values(),key=len,reverse=True) if len(v)>=5]
    for i,v in enumerate(big):
        v=v if len(v)<=150 else random.Random(i).sample(v,150); wr(f'{d}/k{i}.fa',{n:neg[n] for n in v})
        run(f'mafft --auto --thread 1 {d}/k{i}.fa > {d}/k{i}.afa && hmmbuild --amino -n FungalRicin{i+1:02d} {d}/k{i}.hmm {d}/k{i}.afa')
    run('cat '+' '.join([f'{d}/k{i}.hmm' for i in range(len(big))]+[f'{W}/trefoil.hmm'])+f' > {W}/{tag}.Decoys.hmm'); return len(big)
def score(tag,name,seqs):
    if not seqs: return {}
    f=f'{W}/{tag}.{name}.fa'; wr(f,seqs)
    # GllAll runs with the normal speed filters, as in a real search. The others use --max, so no decoy score is lost to a filter.
    r=[search(f'{W}/{tag}.{m}.hmm',f,f'{f}.{m}.dt',1e9,'' if m=='GllAll' else '--max') for m in ('GllAll','GllD1','GllRest','Decoys')]
    o={}
    for n in seqs:
        a,d1,rs,dc=(x.get(n,(-50,9e99,0,0,'')) for x in r); o[n]=(a[0],a[1],d1[0],rs[0],dc[0],dc[4])
    return o
def frag(d,L):
    o={}
    for n,s in d.items():
        if L is None: o[n]=s
        elif len(s)>=L: i=random.randint(0,len(s)-L); o[n]=s[i:i+L]
    return o
LEN=(None,100,75,50)
def job(a):
    tag,ptr,pte,ntr,nte=a; k=build(tag,ptr,ntr); res=[]
    for L in LEN:
        for kind,ids,src in (('pos',pte,dom),('neg',nte,neg)):
            for n,v in score(tag,f'{kind}{L}',frag({x:src[x] for x in ids},L)).items(): res.append((tag,L or 'full',kind,n,n in first,*v))
    return tag,k,res
jobs=[]
gen=sorted({t[1] for t in tax.values()}); random.Random(2).shuffle(gen); gf={g:i%5 for i,g in enumerate(gen)}
ngen=sorted({t[1] for t in ntax.values()}); random.Random(3).shuffle(ngen); nf={g:i%5 for i,g in enumerate(ngen)}
for k in range(5):
    jobs.append((f'fold{k}',[n for n in dom if gf[tax[n][1]]!=k],[n for n in dom if gf[tax[n][1]]==k],[n for n in neg if nf[ntax[n][1]]!=k],[n for n in neg if nf[ntax[n][1]]==k]))
for s in ('Chytridiomycotina','Mortierellomycotina'):
    jobs.append((f'no{s[:6]}',[n for n in dom if tax[n][0]!=s],[n for n in dom if tax[n][0]==s],list(neg),[]))
with ThreadPoolExecutor(4) as ex: R=list(ex.map(job,jobs))
print('decoy clusters per run:',{t:k for t,k,_ in R})
rows=[r for _,_,x in R for r in x]
with gzip.open(OUT+'/heldout_scores.tsv.gz','wt') as f:
    f.write('run\tlength\tset\tdomain\tis_domain1\tgll_bits\tgll_iE_Z1e9\td1_bits\trest_bits\tdecoy_bits\tbest_decoy\n')
    for r in rows: f.write('\t'.join(map(str,r))+'\n')
def rate(x,f): return f'{sum(map(f,x))}/{len(x)}'
summ=[]
for grp,sel in (('genus folds',lambda t:t.startswith('fold')),('no Chytridiomycotina in training',lambda t:t=='noChytri'),('no Mortierellomycotina in training',lambda t:t=='noMortie')):
    for L in ('full',100,75,50):
        x=[r for r in rows if sel(r[0]) and r[1]==L]; p=[r for r in x if r[2]=='pos']; n=[r for r in x if r[2]=='neg']
        find=lambda r:r[6]<=1e-3
        for m in (0,5,10):
            ok=lambda r:find(r) and r[5]-r[9]>=m; d1=lambda r:ok(r) and r[7]>r[8]
            summ.append((grp,L,m,rate(p,find),rate(p,ok),rate(n,find),rate(n,ok),rate([r for r in p if r[4]],d1),rate([r for r in p if not r[4]],d1),rate(n,d1)))
with open(OUT+'/heldout_summary.tsv','w') as f:
    h='test\tlength_aa\tmin_margin_bits\tgellin_found\tgellin_found_and_kept\tdecoy_found\tdecoy_found_and_kept\tdomain1_called_d1\tother_gellin_called_d1\tdecoy_called_d1'; f.write(h+'\n'); print(h)
    for s in summ: f.write('\t'.join(map(str,s))+'\n'); print('\t'.join(map(str,s)))
# ---------- final profiles from all data
k=build('final',list(dom),list(neg))
for m in ('GllAll','GllD1','GllRest','Decoys'): run(f'cp {W}/final.{m}.hmm {OUT}/profiles/{m}.hmm')
print('final decoy profiles: fungal',k,'+ Pfam',len(acc))
# ---------- Swiss-Prot: independent negatives, final profiles
sw=rd(SPROT); ch=[{} for _ in range(8)]
for i,(n,s) in enumerate(sw.items()): ch[i%8][n]=s
def sws(i): wr(f'{W}/sw{i}.fa',ch[i]); return search(f'{W}/final.GllAll.hmm',f'{W}/sw{i}.fa',f'{W}/sw{i}.dt',1e4)
hit={}
with ThreadPoolExecutor(8) as ex:
    for b in ex.map(sws,range(8)): hit.update({n:v for n,v in b.items() if v[1]<=1e-3})
sc=score('final','swhit',{n:sw[n] for n in hit}) if hit else {}
print('Swiss-Prot proteins',len(sw),'GllAll i-E<=1e-3 (Z=1e9):',len(hit)); 
for m in (0,5,10): print(' kept with margin >=',m,':',sum(v[0]-v[4]>=m for v in sc.values()))
with open(OUT+'/swissprot_hits.tsv','w') as f:
    f.write('protein\tgll_bits\tgll_iE_Z1e9\td1_bits\trest_bits\tdecoy_bits\tbest_decoy\n')
    for n,v in sorted(sc.items(),key=lambda x:-x[1][0]): f.write(n+'\t'+'\t'.join(map(str,v))+'\n')
