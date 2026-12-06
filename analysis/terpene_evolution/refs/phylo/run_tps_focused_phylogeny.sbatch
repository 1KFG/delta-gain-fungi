#!/bin/bash
#SBATCH --job-name=tps_phylo
#SBATCH --account=stajichlab
#SBATCH --partition=stajichlab
#SBATCH --cpus-per-task=16
#SBATCH --mem=16G
#SBATCH --time=24:00:00
#SBATCH --output=/bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi/analysis/terpene_evolution/logs_struct/phylo_%j.log
module load mafft/7.490
module load iqtree/2.2.2.6
ROOT=/bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi/analysis/terpene_evolution
cd "$ROOT/results/phylo" || exit 1
mafft --thread 16 --auto "$ROOT/refs/phylo/tps_focused_input.fasta" > tps_focused.aln.fa 2> mafft.log
iqtree2 -s tps_focused.aln.fa -m Q.pfam+R6 -bb 1000 -nt 16 -pre tps_focused -redo
