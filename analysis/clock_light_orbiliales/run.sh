#!/usr/bin/bash
#SBATCH -J clocklight
#SBATCH -p short
#SBATCH -c 8
#SBATCH --mem=16G
#SBATCH -t 1:00:00
#SBATCH -o /bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/arthrobotrys_clock_light_20261202/run.%j.log
set -euo pipefail
module load diamond/2.1.12
W=/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/arthrobotrys_clock_light_20261202
P=/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/input/pep
cd $W
tail -n +2 subjects.tsv | cut -f3 | while read -r f; do zcat $P/$f; done > $SCRATCH/db.faa
diamond makedb --in $SCRATCH/db.faa -d $SCRATCH/db --threads 8 --quiet
diamond blastp -q refs_ncrassa.faa -d $SCRATCH/db -o hits_all.tsv --outfmt 6 qseqid sseqid pident length qlen slen evalue bitscore qcovhsp scovhsp \
  --sensitive -e 1e-5 --max-target-seqs 0 --threads 8 --quiet
wc -l hits_all.tsv
