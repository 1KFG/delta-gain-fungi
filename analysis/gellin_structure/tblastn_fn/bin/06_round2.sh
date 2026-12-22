#!/bin/bash -l
# Round 2: more queries (Gll arrays only) against the focal genomes, 7 at a time.
# Queries: E. parvispora unannotated array (ORFs from the genome), the other two C. replicatum loci,
# one annotated Mortierellomycotina gellin, and Linderina F43C8248_006593 (divergent), each with a reversed decoy.
set -eo pipefail
D=${1:?usage: 06_round2.sh <tblastn_fn dir>}; export D
module load ncbi-blast/2.17.0+
mkdir -p $D/round2
one(){ N=/bigdata/stajichlab/shared/projects/1KFG/2026/NCBI_fungi/source/NCBI_ASM; T=${SCRATCH:?}/gellin_r2/$2; mkdir -p $T
 zcat $N/$1/$1_genomic.fna.gz > $T/g.fa; makeblastdb -in $T/g.fa -dbtype nucl -out $T/g >/dev/null
 tblastn -query $D/queries_round2.faa -db $T/g -evalue 10 -dbsize 50000000 -seg yes -max_target_seqs 5000 -outfmt "6 qseqid sseqid pident length qstart qend sstart send evalue bitscore slen" | gzip > $D/round2/$2.tsv.gz; rm -r $T; }
export -f one
awk -F'\t' '$17=="focal"||$6=="Linderina"{print $9+0"\t"$1" "$2}' $D/targets.tsv | sort -k1,1nr | cut -f2 | xargs -P 7 -L 1 bash -c 'set -eo pipefail; one $0 $1 || echo FAILED $0'
echo "$(ls $D/round2 | wc -l) genomes searched"
