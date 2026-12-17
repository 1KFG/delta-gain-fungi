#!/usr/bin/python3.12
"""Build the RNA-seq-corrected chytrid gellin (BFD CDS with the 330-bp intron 79,423-79,752 spliced out), check it, and write
fold windows. Run from analysis/gellin_structure. Outputs in corrected_fold/."""
import gzip,re,subprocess
from Bio import SeqIO,Align
from Bio.Seq import Seq
B='/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/genome_annotation/Cladochytrium_replicatum_JEL_714/predict_results/Cladochytrium_replicatum_JEL_714.'
sc={r.id:str(r.seq) for r in SeqIO.parse(gzip.open(B+'scaffolds.fa.gz','rt'),'fasta') if r.id=='JAHLKD010000102.1'}['JAHLKD010000102.1']
ex=[]
for l in gzip.open(B+'gff3.gz','rt'):
    x=l.rstrip('\n').split('\t')
    if len(x)>8 and x[2]=='CDS' and 'F3B19FD7_013580' in x[8]: ex.append((int(x[3]),int(x[4]),x[6],x[7]))
ex.sort(); assert all(e[2]=='+' for e in ex)
cds=''.join(sc[a-1:b] for a,b,_,_ in ex)
bfd=str(Seq(cds).translate()).rstrip('*')
ref=[str(r.seq) for r in SeqIO.parse('report/full_pair.fa','fasta') if r.id=='Crep'][0]
print('BFD CDS translation equals the BFD protein used in the report:',bfd==ref,len(bfd))
I=(79423,79752); new=[]
for a,b,_,_ in ex:
    if a<=I[0] and I[1]<=b: new+= [(a,I[0]-1),(I[1]+1,b)]
    else: new.append((a,b))
ccds=''.join(sc[a-1:b] for a,b in new)
cor=str(Seq(ccds).translate()).rstrip('*')
print('corrected protein length',len(cor),'internal stops',cor.count('*'),'; removed',len(bfd)-len(cor),'aa')
# locate the junction by common prefix and suffix
k=0
while bfd[k]==cor[k]: k+=1
m=0
while bfd[-1-m]==cor[-1-m]: m+=1
print('first difference at residue',k+1,'; last',m,'residues identical at the C-terminus; removed block in BFD numbering',k+1,'to',len(bfd)-m)
rem=bfd[k:len(bfd)-m]; print('removed block',len(rem),'aa (differs from a pure deletion if the junction is ambiguous)')
jgi=str(next(SeqIO.parse('transcript_check/KAI8801330.1.faa','fasta')).seq)
al=Align.PairwiseAligner(); al.mode='global'; al.substitution_matrix=Align.substitution_matrices.load('BLOSUM62'); al.open_gap_score=-11; al.extend_gap_score=-1
for name,s in (('BFD',bfd),('corrected',cor)):
    a=al.align(s,jgi)[0]; q=a.aligned[0]; t=a.aligned[1]
    ident=sum(1 for (qa,qb),(ta,tb) in zip(q,t) for i in range(qb-qa) if s[qa+i]==jgi[ta+i]); alen=sum(qb-qa for qa,qb in q)
    gaps=[(q[i][1],q[i+1][0],t[i][1],t[i+1][0]) for i in range(len(q)-1) if (q[i+1][0]-q[i][1])>2 or (t[i+1][0]-t[i][1])>2]
    print(f'{name} vs JGI KAI8801330.1: identity {ident}/{alen} aligned residues ({100*ident/alen:.1f}%); indels >2 aa (query end,query next start,JGI end,JGI next):',gaps)
SeqIO.write([SeqIO.SeqRecord(Seq(cor),id='Crep_corrected',description='BFD F3B19FD7_013580-T1 with 330-bp intron removed')],'corrected_fold/Crep_corrected.faa','fasta')
J=k  # 0-based index of the first removed residue in BFD numbering
# gll hits on the corrected protein
open('corrected_fold/_c.fa','w').write('>Crep_corrected\n'+cor+'\n')
subprocess.run(['hmmsearch','--domtblout','corrected_fold/corrected_gll.dom','-o','/dev/null','-E','1','bfd/gll.hmm','corrected_fold/_c.fa'],check=True)
def hits(f,pid):
    out=[]
    for l in open(f):
        if l[0]=='#':continue
        x=l.split()
        if x[0]==pid and float(x[13])>=10: out.append((int(x[17]),int(x[18]),float(x[13])))
    return sorted(out)
print('Gll domain hits, bit score >= 10 (E-values are not comparable: the old search used the full 9.5M-protein set, this one a single protein):')
print(' BFD protein      :',hits('bfd/targets_gll.dom','F3B19FD7_013580-T1'))
print(' corrected protein:',hits('corrected_fold/corrected_gll.dom','Crep_corrected'))
# fold windows (corrected coordinates, 1-based). Junction lies between corrected residues J and J+1.
juncc=J
W={}
W['corr_1250-1560_d6_junction_d7']=cor[1249:1560]
W['corr_gap_1317-1424']=cor[1316:1424]
W['removed_block_BFDonly']=rem
W['bfd_1250-1672_d6_extra_d7']=bfd[1249:1672]
# JGI window: align corrected window ends into JGI
a=al.align(cor,jgi)[0]; q=a.aligned[0]; t=a.aligned[1]
def tomap(pos):
    for (qa,qb),(ta,tb) in zip(q,t):
        if qa<=pos<qb: return ta+(pos-qa)
    return None
j0=tomap(1249)
end=1559
while tomap(end) is None: end-=1
j1=tomap(end); print('corrected residue',end+1,'is the last window residue that maps to JGI (1525-1567 are absent from JGI)')
print('JGI window corresponding to corrected 1250-1560:',j0+1,'-',j1+1)
W['jgi_%d-%d_d6_junction_d7'%(j0+1,j1+1)]=jgi[j0:j1+1]
with open('corrected_fold/fold_in.fa','w') as f:
    for k_,v in W.items(): f.write(f'>{k_}\n{v}\n')
print({k_:len(v) for k_,v in W.items()}); print('junction after corrected residue',J,'(BFD residues',J+1,'to',J+len(rem),'removed)')
# are the d7 and HAD sequences the same as in the corrected protein?
for nm,(a_,b_) in {'d7':(1535,1672),'HAD-last300':(len(bfd)-300+1,len(bfd))}.items():
    seg=bfd[a_-1:b_]; print(nm,'sequence present unchanged in the corrected protein:',seg in cor)
