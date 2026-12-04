#!/bin/bash
#SBATCH -p intel
#SBATCH -c 16
#SBATCH --mem=64G
#SBATCH --time=3-00:00:00
#SBATCH -J mco_dense_tree
#SBATCH -o /bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi_wt_laccase/analysis/pathway_census/results/mco_dense_tree/slurm-%j.out
# Dense MCO tree: mafft alignment, clipkit trimming, IQ-TREE 3 with model selection and ultrafast bootstrap.
# Env: PC_ROOT (analysis/pathway_census), inputs in $PC_ROOT/results/mco_dense_tree/dense_set.faa. IQ-TREE resumes from its checkpoint if the job is resubmitted.
set -uo pipefail
cd "${PC_ROOT:?}"
module load mafft/7.505
module load clipkit/1.3.0
module load iqtree/3.0.1
O=results/mco_dense_tree
[ -s $O/dense.aln.faa ] || mafft --thread 16 --auto $O/dense_set.faa > $O/dense.aln.faa 2> $O/mafft.log
[ -s $O/dense.trim.faa ] || clipkit $O/dense.aln.faa -m smart-gap -o $O/dense.trim.faa > $O/clipkit.log 2>&1
python3.12 -c "
from Bio import SeqIO
a=list(SeqIO.parse('$O/dense.aln.faa','fasta')); t=list(SeqIO.parse('$O/dense.trim.faa','fasta'))
print('sequences',len(a),'aligned columns',len(a[0].seq),'trimmed columns',len(t[0].seq))" | tee $O/trim_summary.txt
# model selection restricted to common protein models, then tree with 1000 ultrafast bootstraps and SH-aLRT
iqtree3 -s $O/dense.trim.faa -m MFP -mset LG,WAG,JTT,Q.pfam,Q.insect -mrate G4,R4 -B 1000 --alrt 1000 -bnni -T 16 --prefix $O/dense --seed 20261203
echo finished $?
