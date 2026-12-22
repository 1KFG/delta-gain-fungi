#!/usr/bin/python3.12
"""Add extra proteins to the HAD tail table without changing the existing alignment columns.
Run from analysis/gellin_structure after: module load mafft.
Takes had_motifs/tails.aln (43 tails), adds the last 300 aa of each extra protein with `mafft --add`, reads the residue at the
six structure-mapped Mucor sites (window positions of F750FE6D_010098; had_propagate.py / motif_figs.py), and writes
had_motifs/tail_motifs.tsv with the extra rows appended. Checks that the 43 old rows are reproduced exactly."""
import subprocess,sys,csv
from Bio import SeqIO,AlignIO
EXTRA={'F3B19FD7_002675-T1':'Cladochytrium replicatum','F3B19FD7_011026-T1':'Cladochytrium replicatum','F8CE6C00_006403-T1':'Nowakowskiella sp. JEL0078','F58B3FB2_008053-T1':'Nowakowskiella sp. JEL0407'}
SRC='all_ZZF/had_check/full.faa'
MUCSITES=[69,73,149,186,216,248]   # windows positions of sites 8,12,124,154,183,223 in the Mucor tail
aln={r.id:str(r.seq) for r in AlignIO.read('had_motifs/tails.aln','fasta')}
Mu=[p for p in aln if p.startswith('F750FE6D_010098')][0]
def col_of(row,pos):
    k=0
    for c,ch in enumerate(row):
        if ch!='-':
            k+=1
            if k==pos: return c
cols=[col_of(aln[Mu],p) for p in MUCSITES]
old=[l.rstrip('\n').split('\t') for l in open('had_motifs/tail_motifs.tsv')]
hdr,old=old[0],[r for r in old[1:] if r[0] in aln]
# check: the columns reproduce the stored table
bad=[r[0] for r in old if [aln[r[0]][c] for c in cols]!=r[3:9]]
print('old rows',len(old),'; rows not reproduced by the column rule:',len(bad),bad[:3]); 
if bad: sys.exit('column rule does not reproduce the existing table')
src={r.id:str(r.seq) for r in SeqIO.parse(SRC,'fasta')}
with open('had_motifs/extra_tails.fa','w') as f:
    for k in EXTRA: f.write(f'>{k}\n{src[k][-300:]}\n')
subprocess.run('mafft --add had_motifs/extra_tails.fa --keeplength --thread 4 had_motifs/tails.aln > had_motifs/tails_plus.aln 2>/dev/null',shell=True,check=True)
new={r.id:str(r.seq) for r in AlignIO.read('had_motifs/tails_plus.aln','fasta')}
assert all(new[k]==aln[k] for k in aln), 'existing rows changed'
with open('had_motifs/tail_motifs.tsv','w') as f:
    f.write('\t'.join(hdr)+'\n')
    for r in old: f.write('\t'.join(r)+'\n')
    for k,sp in EXTRA.items():
        f.write(f'{k}\tChyt\t{sp}\t'+'\t'.join(new[k][c] for c in cols)+'\n'); print(k,sp,[new[k][c] for c in cols],'gaps in window:',new[k].count('-'))
