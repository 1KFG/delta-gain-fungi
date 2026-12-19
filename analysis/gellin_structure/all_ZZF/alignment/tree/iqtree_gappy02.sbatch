#!/bin/bash
#SBATCH -p short -c 16 --mem=16g --time=02:00:00 -J gll_iqtree
#SBATCH --out=/bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi/analysis/gellin_structure/all_ZZF/alignment/logs/iqtree_%j.log
module load iqtree/3.0.1
cd /bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi/analysis/gellin_structure/all_ZZF/alignment/tree
iqtree3 -s gappy02.phy_names.faa -m MFP -B 1000 --alrt 1000 -T $SLURM_CPUS_PER_TASK --prefix gappy02 --seed 12345
