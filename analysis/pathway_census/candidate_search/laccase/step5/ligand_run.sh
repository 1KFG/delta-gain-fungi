#!/bin/bash
set -uo pipefail
module load mafft/7.505; module load ncbi-blast/2.17.0+
cd /bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi_wt_laccase/analysis/pathway_census
L=$SCRATCH_LT; R=results/step5/melanin_laccase/laccase_agaricomycotina
mafft --thread 4 --add $L/queries.faa --keeplength $R/ref_set.aln.faa > $L/added.aln.faa 2> $L/mafft.log
blastp -query $L/queries.faa -db /bigdata/stajichlab/llofgren/swissprot -outfmt '6 qseqid sseqid pident length qcovs evalue bitscore stitle' -max_target_seqs 5 -evalue 1e-5 -num_threads 4 > $L/blast.tsv 2> $L/blast.log
echo done $?
