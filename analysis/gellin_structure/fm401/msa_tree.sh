#!/bin/bash
#SBATCH -p short
#SBATCH -N 1 -n 1 -c 16
#SBATCH --mem=32G
#SBATCH -t 2:00:00
#SBATCH -J gll401_fm_tree
#SBATCH -o /bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi_wt_gellin_fm/analysis/gellin_structure/fm401/msa_tree_%j.out
set -euo pipefail
G=/bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi_wt_gellin_fm/analysis/gellin_structure
cd $G/fm401
module load iqtree/2.2.2.6 trimal/1.5.1
T="${SCRATCH:?}/fm401_tmp"; mkdir -p $T
mkdir -p pdb_in; for f in pdb/*.pdb; do ln -sf $G/fm401/$f pdb_in/$(basename $f); done
pixi exec -c conda-forge -c bioconda -s foldmason foldmason easy-msa pdb_in fm401 $T --threads 16 --report-mode 0
/usr/bin/python3.12 - <<'P'
from Bio import AlignIO
a=AlignIO.read("fm401_aa.fa","fasta"); L=a.get_alignment_length(); n=len(a)
print("fm401_aa.fa: %d sequences, %d columns, gap fraction %.2f"%(n,L,sum(str(r.seq).count('-') for r in a)/(n*L)))
P
trimal -in fm401_aa.fa -out fm401_trim.aln -gt 0.5
/usr/bin/python3.12 - <<'P'
from Bio import AlignIO
a=AlignIO.read("fm401_trim.aln","fasta"); L=a.get_alignment_length(); n=len(a)
print("fm401_trim.aln: %d sequences, %d columns, gap fraction %.2f"%(n,L,sum(str(r.seq).count('-') for r in a)/(n*L)))
P
iqtree2 -s fm401_trim.aln -m Q.yeast+R7 -B 1000 --bnni -T 16 --prefix fm401 -seed 20261217 > fm401.stdout 2>&1
tail -3 fm401.log
