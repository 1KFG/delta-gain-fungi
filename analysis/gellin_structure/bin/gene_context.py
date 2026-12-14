#!/usr/bin/python3.12
"""GC and exon count of the two gellin genes against the genome-wide CDS distribution (BFD funannotate output)."""
import gzip,statistics as st
from Bio import SeqIO
R='/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/genome_annotation/'
gc=lambda s:100*(s.upper().count('G')+s.upper().count('C'))/len(s)
for tag,sp,gene in (('chytrid','Cladochytrium_replicatum_JEL_714','F3B19FD7_013580-T1'),('mucor','Mucor_lusitanicus_CBS_277.49','F750FE6D_010098-T1')):
    b=f'{R}{sp}/predict_results/{sp}'
    cds={r.id:str(r.seq) for r in SeqIO.parse(gzip.open(b+'.cds-transcripts.fa.gz','rt'),'fasta')}
    allgc=[gc(s) for s in cds.values() if len(s)>300]; mu,sd=st.mean(allgc),st.pstdev(allgc)
    ex=sum(1 for l in gzip.open(b+'.gff3.gz','rt') if l.count('\t')>7 and l.split('\t')[2]=='CDS' and gene.replace('-T1','') in l.split('Parent=')[-1].split(';')[0])
    print(f'{tag}: {gene} CDS {len(cds[gene])} nt GC {gc(cds[gene]):.1f}% (genome {mu:.1f}+/-{sd:.1f}, z={(gc(cds[gene])-mu)/sd:.2f}) exons {ex} genes {len(cds)}')
