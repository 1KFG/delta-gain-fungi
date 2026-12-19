#!/bin/bash -l
#SBATCH --job-name=sptree_align
#SBATCH -p batch
#SBATCH -c 32
#SBATCH --mem=64g
#SBATCH --time=12:00:00
#SBATCH --output=/bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi/analysis/species_tree_earlydiverging/logs/align_%j.log
set -eo pipefail
module load phyling/2.3.1
cd /bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi/analysis/species_tree_earlydiverging
# 292 genomes x 1122 fungi_odb12 HMMs; bitscore cutoffs from scores_cutoff; hmmalign + clipkit trim
phyling align -I /bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi/analysis/species_tree_earlydiverging/input_pep -m $HOME/.phyling/fungi_odb12/hmms -o /bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi/analysis/species_tree_earlydiverging/align -t $SLURM_CPUS_PER_TASK
