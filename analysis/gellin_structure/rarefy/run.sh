#!/bin/bash
#SBATCH -p stajichlab
#SBATCH -N 1 -n 1 -c 4
#SBATCH --mem=8G
#SBATCH -t 4:00:00
#SBATCH -J gll_rarefy
#SBATCH --array=1-13
#SBATCH -o /bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi_wt_gellin_fm/analysis/gellin_structure/rarefy/run_%A_%a.out
set -euo pipefail
G=/bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi_wt_gellin_fm/analysis/gellin_structure
cd $G/rarefy
module load iqtree/2.2.2.6
W="${SCRATCH:?}/rar_$SLURM_ARRAY_TASK_ID"; mkdir -p $W
iqtree2 -s task_$SLURM_ARRAY_TASK_ID.fa -m Q.yeast+R7 -B 1000 --bnni -T 4 --prefix $W/t -seed 20261222 > $W/stdout 2>&1 || { tail -5 $W/stdout; exit 1; }
cp $W/t.treefile t$SLURM_ARRAY_TASK_ID.treefile; cp $W/t.contree t$SLURM_ARRAY_TASK_ID.contree; cp $W/t.iqtree t$SLURM_ARRAY_TASK_ID.iqtree
grep "Log-likelihood of the tree\|Total CPU" t$SLURM_ARRAY_TASK_ID.iqtree
