#!/bin/bash
#SBATCH -p batch -N 1 -n 1 -c 12 --mem 32G -t 6:00:00 -J share_mm -o /bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi_wt_sharing/analysis/bgc_subset/sharing/logs/share_mm_%A_%a.log
#SBATCH --array=30,70
set -euo pipefail
module load mmseqs2/20-ae60e
CEN=/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/gcf_census_20261206
OUT=/bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi_wt_sharing/analysis/bgc_subset/sharing/mmseqs_thr
T=${SCRATCH:?}/mm$SLURM_ARRAY_TASK_ID; mkdir -p $T; cd $T
ID=$(python3 -c "print($SLURM_ARRAY_TASK_ID/100)")
mmseqs easy-cluster $CEN/core_proteins.faa clu$SLURM_ARRAY_TASK_ID tmp --min-seq-id $ID -c 0.8 --cov-mode 0 --threads 12
gzip -f clu${SLURM_ARRAY_TASK_ID}_cluster.tsv; cp clu${SLURM_ARRAY_TASK_ID}_cluster.tsv.gz $OUT/
echo finished
