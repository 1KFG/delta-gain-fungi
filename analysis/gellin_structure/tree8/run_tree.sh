#!/bin/bash
#SBATCH -p short
#SBATCH -N 1 -n 1 -c 16
#SBATCH --mem=16G
#SBATCH -t 2:00:00
#SBATCH -J gll_tree8
#SBATCH -o tree8/run_tree_%j.out
set -euo pipefail
module load mafft/7.505 2>/dev/null || module load mafft
module load iqtree/2.2.2.6
cd "$GELLIN_DIR/tree8"
mafft --localpair --maxiterate 1000 --thread 16 domains.fa > domains.aln
iqtree2 -s domains.aln -m MFP -B 1000 --bnni -T 16 --prefix gll8 -seed 20261215 2>&1 | tail -5 || iqtree -s domains.aln -m MFP -B 1000 -bnni -T 16 --prefix gll8 -seed 20261215
