#!/bin/bash
# Search one genome (raw NCBI assembly). Usage: 02_search_genome.sh <ASMID> <LOCUSTAG> <tblastn_fn dir>
# Needs hmmer/3.4 and ncbi-blast/2.17.0+ loaded, and $SCRATCH.
set -eo pipefail
A=$1; L=$2; D=$3
N=/bigdata/stajichlab/shared/projects/1KFG/2026/NCBI_fungi/source/NCBI_ASM
T=${SCRATCH:?}/gellin_fn/$L; mkdir -p $T $D/hits
[ -s $D/hits/$L.done ] && exit 0
zcat $N/$A/${A}_genomic.fna.gz > $T/g.fa
makeblastdb -in $T/g.fa -dbtype nucl -out $T/g > /dev/null
# Fixed -dbsize makes E-values comparable between genomes.
tblastn -query $D/queries_with_decoys.faa -db $T/g -evalue 10 -dbsize 50000000 -seg yes -max_target_seqs 5000 \
  -outfmt "6 qseqid sseqid pident length qstart qend sstart send evalue bitscore slen" | gzip > $T/tb.gz
# Six-frame, stop-to-stop ORFs >= 30 aa. Headers keep source contig and coordinates. Fixed -Z.
esl-translate -l 30 $T/g.fa > $T/orf.fa
hmmsearch --cpu 1 --noali -Z 1000000 --domZ 1000000 -E 1 --domE 1 \
  --domtblout $T/dom.txt $D/profiles/all4.hmm $T/orf.fa > /dev/null
gzip -c $T/dom.txt > $T/dom.gz
awk '/^>/{if(l)print l; l=0; next}{l+=length($0)}END{print l}' $T/g.fa | sort -nr | gzip > $T/len.gz
mv $T/tb.gz $D/hits/$L.tblastn.tsv.gz; mv $T/dom.gz $D/hits/$L.domtbl.gz; mv $T/len.gz $D/hits/$L.contiglen.gz
date > $D/hits/$L.done; rm -r $T
