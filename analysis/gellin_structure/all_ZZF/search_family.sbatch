#!/bin/bash -l
#SBATCH --job-name=zzf_phmmer
#SBATCH -p short
#SBATCH -c 16
#SBATCH --mem=16g
#SBATCH --time=02:00:00
#SBATCH --output=/bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi/analysis/gellin_structure/all_ZZF/logs/phmmer_%j.log
set -eo pipefail
module load hmmer/3.4
cd /bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi/analysis/gellin_structure/all_ZZF
/usr/bin/python3.12 -I search_family.py $SLURM_CPUS_PER_TASK
