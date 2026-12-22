#!/bin/bash
#SBATCH -p short
#SBATCH -N 1 -n 1 -c 16
#SBATCH --mem=16G
#SBATCH -t 2:00:00
#SBATCH -J gll_small_fm_tree
#SBATCH -o /bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi_wt_gellin_fm/analysis/gellin_structure/fm_small/msa_tree_%j.out
# Trimmed domain set (111 domains): FoldMason tree (prefix fm) and hmmalign control tree (prefix hm) with the same model and trimming as fm401 / tree9 B.
set -euo pipefail
G=/bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi_wt_gellin_fm/analysis/gellin_structure
cd $G/fm_small
module load iqtree/2.2.2.6 trimal/1.5.1 hmmer/3
T="${SCRATCH:?}/fm_small_tmp"; mkdir -p $T pdb_in
/usr/bin/python3.12 - <<'P'
import os
from Bio import SeqIO
G=os.getcwd().rsplit('/',1)[0]
for r in SeqIO.parse('domains_all.fa','fasta'):
    src=f'{G}/fm_small/pdb/{r.id}.pdb'
    if not os.path.exists(src): src=f'{G}/fm401/pdb/{r.id}.pdb'
    assert os.path.exists(src), r.id
    dst=f'pdb_in/{r.id}.pdb'
    if os.path.lexists(dst): os.remove(dst)
    os.symlink(src,dst)
print('linked',len(os.listdir('pdb_in')),'models')
P
stats() { /usr/bin/python3.12 - "$1" <<'P'
import sys
from Bio import AlignIO
a=AlignIO.read(sys.argv[1],"fasta"); L=a.get_alignment_length(); n=len(a)
print("%s: %d sequences, %d columns, gap fraction %.2f"%(sys.argv[1],n,L,sum(str(r.seq).count('-') for r in a)/(n*L)))
P
}
# FoldMason tree
pixi exec -c conda-forge -c bioconda -s foldmason foldmason easy-msa pdb_in fm $T --threads 16 --report-mode 0
stats fm_aa.fa; trimal -in fm_aa.fa -out fm_trim.aln -gt 0.5; stats fm_trim.aln
iqtree2 -s fm_trim.aln -m Q.yeast+R7 -B 1000 --bnni -T 16 --prefix fm -seed 20261217 > fm.stdout 2>&1; tail -2 fm.log
# hmmalign control tree on the same domains
hmmalign --amino --trim -o hm.sto ../bfd/gll.hmm domains_all.fa
/usr/bin/python3.12 ../tree9/hmm_to_fasta.py hm.sto hm_full.aln
stats hm_full.aln; trimal -in hm_full.aln -out hm_trim.aln -gt 0.5; stats hm_trim.aln
iqtree2 -s hm_trim.aln -m Q.yeast+R7 -B 1000 --bnni -T 16 --prefix hm -seed 20261217 > hm.stdout 2>&1; tail -2 hm.log
