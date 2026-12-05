#!/bin/bash
#SBATCH -p intel
#SBATCH -c 16
#SBATCH --mem=32G
#SBATCH --time=1-00:00:00
#SBATCH -J mco_au
#SBATCH -o /bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi_wt_laccase/analysis/pathway_census/results/mco_focused_tree/au-slurm-%j.out
# AU test on the focused MCO set. Step 1: constrained ML search for each constraint in constraints/*.nwk (-g, fixed model).
# Step 2: AU test over the ML tree and the four constrained ML trees (-z, -zb 10000, -au).
set -uo pipefail
cd "${PC_ROOT:?}"
module load iqtree/3.0.1
command -v iqtree3 > /dev/null || { echo "missing iqtree3"; exit 1; }
O=results/mco_focused_tree
M=Q.PFAM+R4
for c in H_basidio H_fet3 H_asco H_cryp; do
  iqtree3 -s $O/focused.trim.faa -m $M -g $O/constraints/$c.nwk -T 16 --prefix $O/constr_$c --seed 20261204 -quiet
done
cat $O/focused.treefile > $O/au_trees.nwk
for c in H_basidio H_fet3 H_asco H_cryp; do cat $O/constr_$c.treefile >> $O/au_trees.nwk; done
iqtree3 -s $O/focused.trim.faa -m $M -te $O/focused.treefile -z $O/au_trees.nwk -zb 10000 -au -T 16 --prefix $O/au --seed 20261204
echo finished $?
