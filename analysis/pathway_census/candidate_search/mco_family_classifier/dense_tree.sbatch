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
# the clipkit module loads miniconda3, whose activation fails in a batch shell; put the tool on PATH directly
command -v clipkit > /dev/null || export PATH=/opt/linux/rocky/8.x/x86_64/pkgs/clipkit/1.3.0/bin:$PATH
for t in mafft clipkit iqtree3; do command -v $t > /dev/null || { echo "missing $t"; exit 1; }; done
O=results/mco_dense_tree
[ -s $O/dense.aln.faa ] || mafft --thread 16 --auto $O/dense_set.faa > $O/dense.aln.faa 2> $O/mafft.log
# trim: keep columns with at most 50% gaps (487 of 24,616 in the first alignment), then drop sequences covering less than 50% of those columns
if [ ! -s $O/dense.trim.faa ]; then
  clipkit $O/dense.aln.faa -m gappy -g 0.5 -o $O/dense.gappy.faa > $O/clipkit.log 2>&1
  python3.12 - <<PY
from Bio import SeqIO
a = list(SeqIO.parse("$O/dense.gappy.faa", "fasta")); n = len(a[0].seq)
keep = [r for r in a if sum(c != "-" for c in r.seq) / n >= 0.5]
SeqIO.write(keep, "$O/dense.trim.faa", "fasta")
open("$O/dropped_low_coverage.txt", "w").write("".join(r.id + "\t" + str(round(sum(c != "-" for c in r.seq) / n, 3)) + "\n" for r in a if r.id not in {k.id for k in keep}))
print("sequences", len(a), "kept", len(keep), "trimmed columns", n)
PY
fi
# model selection restricted to common protein models, then tree with 1000 ultrafast bootstraps and SH-aLRT
iqtree3 -s $O/dense.trim.faa -m MFP -mset LG,WAG,JTT,Q.pfam,Q.insect -mrate G4,R4 -B 1000 --alrt 1000 -bnni -T 16 --prefix $O/dense --seed 20261203
echo finished $?
