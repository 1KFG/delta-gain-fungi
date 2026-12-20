#!/bin/bash
#SBATCH -p short
#SBATCH -N 1 -n 1 -c 16
#SBATCH --mem=16G
#SBATCH -t 2:00:00
#SBATCH -J gll9_auA
#SBATCH -o /bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi/analysis/gellin_structure/tree9/au_%x_%j.out
set -euo pipefail
module load iqtree/2.2.2.6
cd /bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi/analysis/gellin_structure/tree9
/usr/bin/python3.12 ../bin/placement_au.py . A.aln gll9A.treefile auA 16
