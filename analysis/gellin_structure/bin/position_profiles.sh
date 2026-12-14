#!/bin/bash
# Build one HMM per Gll position (G1..G10) from the representative species, leaving out all Mucor species,
# then score the Mucor and chytrid domains against all ten. Run from analysis/gellin_structure/bfd after
# gll_table_tree.py and report/gll_domains_pair.fa exist.
set -euo pipefail
module load hmmer/3; module load mafft/7.505
cd "$(dirname "$0")/../bfd" 2>/dev/null || cd bfd
mkdir -p pos
/usr/bin/python3.12 - <<'P'
import csv,collections
from Bio import SeqIO
meta={r['id']:r for r in csv.DictReader(open('gll_domains_rep.tsv'),delimiter='\t')}
seq={r.id:str(r.seq) for r in SeqIO.parse('gll_domains_rep.fa','fasta')}
by=collections.defaultdict(list)
for i,m in meta.items():
    if m['n_gll_in_protein']=='10' and not m['species'].startswith('Mucor'): by[int(m['domain_index'])].append(i)
for k,v in by.items(): open(f'pos/G{k}.fa','w').write(''.join(f'>{i}\n{seq[i]}\n' for i in v))
P
for k in 1 2 3 4 5 6 7 8 9 10; do mafft --auto --quiet pos/G$k.fa > pos/G$k.aln; hmmbuild -n G$k pos/G$k.hmm pos/G$k.aln >/dev/null; done
cat pos/G?.hmm pos/G10.hmm > pos/allG.hmm; hmmpress -f pos/allG.hmm >/dev/null
hmmscan --max --domtblout ../report/pos_scan.dom -o /dev/null pos/allG.hmm ../report/gll_domains_pair.fa
