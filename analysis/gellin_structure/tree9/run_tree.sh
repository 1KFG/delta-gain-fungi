#!/bin/bash
# usage: sbatch --export=ALL,GELLIN_DIR=...,ALN=A|B tree9/run_tree.sh
#SBATCH -p short
#SBATCH -N 1 -n 1 -c 16
#SBATCH --mem=16G
#SBATCH -t 2:00:00
#SBATCH -J gll9_tree
#SBATCH -o tree9/run_tree_%x_%j.out
set -euo pipefail
module load hmmer/3 iqtree/2.2.2.6 trimal/1.5.1
module load mafft/7.505 2>/dev/null || module load mafft
cd "$GELLIN_DIR/tree9"
if [ "$ALN" = "A" ]; then
  mafft --localpair --maxiterate 1000 --thread 16 domains.fa > A.aln
  PFX=gll9A; IN=A.aln
else
  hmmalign --amino --trim -o B.sto ../bfd/gll.hmm domains.fa
  /usr/bin/python3.12 hmm_to_fasta.py B.sto B_full.aln
  trimal -in B_full.aln -out B.aln -gt 0.5
  PFX=gll9B; IN=B.aln
fi
python3.12 - <<P
from Bio import AlignIO
a=AlignIO.read("$IN","fasta"); L=a.get_alignment_length(); n=len(a)
gap=sum(str(r.seq).count('-') for r in a)/(n*L)
print("$IN: %d sequences, %d columns, gap fraction %.2f"%(n,L,gap))
P
iqtree2 -s $IN -m Q.yeast+R7 -B 1000 --bnni -T 16 --prefix $PFX -seed 20261217 > $PFX.stdout 2>&1
tail -3 $PFX.log
