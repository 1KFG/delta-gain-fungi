#!/bin/bash -l
#SBATCH --job-name=gll_mafft
#SBATCH -p short
#SBATCH -c 16
#SBATCH --mem=32g
#SBATCH --time=02:00:00
#SBATCH --output=/bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi/analysis/gellin_structure/all_ZZF/alignment/logs/mafft_%j.log
set -eo pipefail
module load mafft/7.505
cd /bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi/analysis/gellin_structure/all_ZZF/alignment
# full-length proteins; FFT-NS-i style refinement (2 iterations) to stay inside the 2 h limit for 87 sequences of up to 14 kb
mafft --retree 2 --maxiterate 2 --thread $SLURM_CPUS_PER_TASK --reorder selected.faa > family_full_length.mafft.faa
echo done
