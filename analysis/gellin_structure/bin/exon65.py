#!/usr/bin/python3.12
"""Examine the 6.5-kb internal exon (81,327-87,812) of the chytrid gellin gene. Run from analysis/gellin_structure with
transcript_check/locus.bam present (samtools on PATH). Prints repeat structure, splice-motif and mapping-quality evidence."""
import gzip,re,subprocess,collections,statistics as st
from Bio import SeqIO
from Bio.Seq import Seq
B='/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/genome_annotation/Cladochytrium_replicatum_JEL_714/predict_results/Cladochytrium_replicatum_JEL_714.'
chrom='JAHLKD010000102.1'
sc=[str(r.seq) for r in SeqIO.parse(gzip.open(B+'scaffolds.fa.gz','rt'),'fasta') if r.id==chrom][0].upper()
A,Z=81327,87812; ex=sc[A-1:Z]; print('exon length',len(ex),'GC %.1f%%'%(100*sum(c in 'GC' for c in ex)/len(ex)))
# 1. DNA repeat structure: identity at each lag
def lagid(L,s=ex):
    n=len(s)-L; m=sum(1 for i in range(n) if s[i]==s[i+L]); return m/n
res=sorted(((lagid(L),L) for L in range(150,3000,1)),reverse=True)[:6]
print('best DNA self-identity by lag (identity, lag bp):',[(round(i,3),L) for i,L in res],'; random expectation about 0.27')
# protein-level repeat: translate frame from exon start (frame set by CDS phase)
prot_all=str(next(SeqIO.parse('corrected_fold/Crep_corrected.faa','fasta')).seq)
bfd=[str(r.seq) for r in SeqIO.parse('report/full_pair.fa','fasta') if r.id=='Crep'][0]
# exon start in BFD protein: cumulative CDS length before the exon
exons=[]
for l in gzip.open(B+'gff3.gz','rt'):
    x=l.split('\t')
    if len(x)>8 and x[2]=='CDS' and 'F3B19FD7_013580' in x[8]: exons.append((int(x[3]),int(x[4])))
exons.sort(); cum=0
for a,b in exons:
    if a==A: break
    cum+=b-a+1
print('exon starts at BFD CDS base',cum+1,'-> residue',cum//3+1,'; exon ends at residue',(cum+Z-A+1)//3)
seg=bfd[cum//3:(cum+Z-A+1)//3]
def paid(L,s=seg):
    n=len(s)-L; return sum(1 for i in range(n) if s[i]==s[i+L])/n
r=sorted(((paid(L),L) for L in range(40,900)),reverse=True)[:6]
print('protein self-identity by lag (identity, lag aa):',[(round(i,3),L) for i,L in r])
# 2. junctions in the exon
reads=subprocess.run(['samtools','view','transcript_check/locus.bam',f'{chrom}:{A}-{Z}'],capture_output=True,text=True).stdout.splitlines()
junc=collections.defaultdict(list); unspl=0; spl=0; mq_s=[]; mq_u=[]; xs=collections.Counter()
for l in reads:
    f=l.split('\t'); pos=int(f[3]); mq=int(f[4]); cig=f[5]; p=pos; has_n=False
    tags={t[:2]:t[5:] for t in f[11:]}
    for n,op in re.findall(r'(\d+)([MIDNS=X])',cig):
        n=int(n)
        if op=='N':
            has_n=True
            if A<=p and p+n-1<=Z: junc[(p,p+n-1)].append((mq,tags.get('XS')))
            p+=n
        elif op in 'MD=X': p+=n
    if has_n: spl+=1; mq_s.append(mq)
    else: unspl+=1; mq_u.append(mq)
print(f'reads overlapping the exon: {len(reads)} (spliced {spl}, unspliced {unspl})')
print('MAPQ spliced reads: median %d, share MAPQ<=1: %.2f | unspliced: median %d, share MAPQ<=1: %.2f'%(st.median(mq_s),sum(m<=1 for m in mq_s)/len(mq_s),st.median(mq_u),sum(m<=1 for m in mq_u)/len(mq_u)))
tot=sum(len(v) for v in junc.values()); print('junctions fully inside the exon:',len(junc),'distinct;',tot,'junction-supporting read records')
def flank(p,L=30): return sc[p-L-1:p-1]
rows=[]
for (d,a),v in sorted(junc.items(),key=lambda kv:-len(kv[1])):
    don=sc[d-1:d+1]; acc=sc[a-2:a]; mot=don+'..'+acc
    # similarity of the 30 bp upstream of donor and upstream of acceptor (identical flanks = alignment ambiguity)
    f1=sc[d-31:d-1]; f2=sc[a-30:a]; ident=sum(x==y for x,y in zip(f1,f2))/30
    # spanning unspliced reads at the donor site (both sides of the donor covered)
    rows.append((len(v),d,a,a-d+1,mot,ident,sum(1 for m,x in v if x),st.median(m for m,x in v)))
print('top junctions: reads, donor, acceptor, intron length, motif, flank identity (30 bp upstream of both ends), reads with XS tag, median MAPQ')
for r in rows[:15]: print('  ',r)
can=sum(r[0] for r in rows if r[4]=='GT..AG'); print('share of junction reads with a GT..AG motif: %.2f'%(can/tot))
print('share with XS strand tag (HISAT2 sets it for canonical motifs): %.2f'%(sum(r[6] for r in rows)/tot))
# spacing between junctions
sp=sorted(set(r[1] for r in rows if r[0]>=5)); import itertools
lens=sorted(set(r[3] for r in rows if r[0]>=20)); print('intron lengths with >=20 reads:',lens[:20])
# 3. fraction spliced at the strongest donor sites
dep=collections.Counter()
for l in reads:
    f=l.split('\t'); pos=int(f[3]); p=pos; cov=[]
    for n,op in re.findall(r'(\d+)([MIDNS=X])',f[5]):
        n=int(n)
        if op in 'M=X': cov.append((p,p+n-1)); p+=n
        elif op in 'DN': p+=n
    for a,b in cov:
        for r in rows[:5]:
            d=r[1]
            if a<=d-5 and d+5<=b: dep[d]+=1
for r in rows[:5]: print(f'donor {r[1]}: spliced reads {r[0]}, unspliced reads spanning the donor +-5 bp {dep[r[1]]}, spliced fraction {r[0]/(r[0]+dep[r[1]]):.2f}')

# 4. contrast: the 17 shared introns, the 330-bp intron and the JGI-only 129-bp intron, same statistics
print('\n== contrast: known introns (spliced reads / spliced+unspliced spanning the donor +-5 bp; 30-bp upstream flank identity; median MAPQ of spliced reads)')
known=[(74959,75022),(75107,75297),(75610,75667),(77025,77087),(77733,77797),(78143,78196),(79139,79191),(80032,80089),(80321,80379),(80683,80731),(80798,80847),(80998,81053),(81159,81215),(81276,81326),(87813,87871),(90369,90430),(90559,90612),(79423,79752),(80487,80615)]
allr=subprocess.run(['samtools','view','transcript_check/locus.bam',f'{chrom}:70000-96000'],capture_output=True,text=True).stdout.splitlines()
parsed=[]
for l in allr:
    f=l.split('\t'); p=int(f[3]); mq=int(f[4]); segs=[]; ns=[]
    for n,op in re.findall(r'(\d+)([MIDNS=X])',f[5]):
        n=int(n)
        if op in 'M=X': segs.append((p,p+n-1)); p+=n
        elif op=='D': p+=n
        elif op=='N': ns.append((p,p+n-1)); p+=n
    parsed.append((mq,segs,ns))
tot_sp=tot_un=0
for d,a in known:
    sp=[mq for mq,segs,ns in parsed if (d,a) in ns]
    un=sum(1 for mq,segs,ns in parsed if not ns and any(x<=d-5 and d+5<=y for x,y in segs))
    ident=sum(x==y for x,y in zip(sc[d-31:d-1],sc[a-30:a]))/30
    tot_sp+=len(sp); tot_un+=un
    print(f'  intron {d}-{a} ({a-d+1} bp): spliced {len(sp)}, unspliced {un}, fraction {len(sp)/max(1,len(sp)+un):.2f}, flank identity {ident:.2f}, median MAPQ {st.median(sp) if sp else 0}')
print('  all known introns pooled: spliced fraction %.2f'%(tot_sp/(tot_sp+tot_un)))
