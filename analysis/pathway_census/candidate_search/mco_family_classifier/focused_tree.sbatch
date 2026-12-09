#!/bin/bash
#SBATCH -p intel
#SBATCH -c 16
#SBATCH --mem=32G
#SBATCH --time=1-00:00:00
#SBATCH -J mco_focused_tree
#SBATCH -o /bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi_wt_laccase/analysis/pathway_census/results/mco_focused_tree/slurm-%j.out
# Focused MCO tree on the set from build_focused_set.py: IQ-TREE 3 model selection, ML tree, 1000 UFBoot, SH-aLRT.
set -uo pipefail
cd "${PC_ROOT:?}"
module load iqtree/3.0.1
command -v iqtree3 > /dev/null || { echo "missing iqtree3"; exit 1; }
O=results/mco_focused_tree
iqtree3 -s $O/focused.trim.faa -m MFP -mset LG,WAG,JTT,Q.pfam,Q.insect -mrate G4,R4 -B 1000 --alrt 1000 -bnni -T 16 --prefix $O/focused --seed 20261204
echo finished $?
