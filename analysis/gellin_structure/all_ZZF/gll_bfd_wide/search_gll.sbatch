#!/bin/bash -l
#SBATCH --job-name=gll_bfd
#SBATCH -p short
#SBATCH -c 16
#SBATCH --mem=16g
#SBATCH --time=02:00:00
#SBATCH --output=/bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi/analysis/gellin_structure/all_ZZF/gll_bfd_wide/logs/gll_%j.log
set -eo pipefail
module load hmmer/3.4
cd /bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi/analysis/gellin_structure/all_ZZF/gll_bfd_wide
/usr/bin/python3.12 -I search_gll.py $SLURM_CPUS_PER_TASK
