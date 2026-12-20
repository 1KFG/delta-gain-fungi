#!/usr/bin/python3.12
"""Scan chytrid Gll domains d1 and d3 for FF (di-phenylalanine) and check conservation in tree8/domains.aln (mafft L-INS-i, 401 domains).
Also reports QxW repeats (the classical ricin-B carbohydrate-binding motif) for context. Run from analysis/gellin_structure."""
import csv,re,collections
from Bio import AlignIO
aln={r.id:str(r.seq) for r in AlignIO.read('tree8/domains.aln','fasta')}
meta={r['id']:r for r in csv.DictReader(open('tree8/domains.tsv'),delimiter='\t')}
cols=len(next(iter(aln.values())))
def colmap(seq):   # residue index (0-based) -> alignment column
    out=[];
    for c,ch in enumerate(seq):
        if ch!='-': out.append(c)
    return out
def pos(n): 
    r=meta[n]; return int(r['idx']) if r['phylum']=='Mucoromycota' and r['n_in_protein']=='10' else None
groups={'Mucorales 10-domain, same position as the chytrid domain':None}
for tag,pid,pg in (('d1','Cladochytrium_replicatum|d1',1),('d3','Cladochytrium_replicatum|d3',None)):
    s=aln[pid]; res=s.replace('-',''); cm=colmap(s)
    ff=[m.start() for m in re.finditer('(?=FF)',res)]
    print(f'\n== chytrid {tag}: {len(res)} aa; FF at residues (1-based within the domain):',[i+1 for i in ff] or 'none')
    for q in re.finditer('(?=Q..W)',res): pass
    print('   QxW-type motifs (Q-x-W, x = any one residue; ricin-B binds sugars at QxW repeats):',[ (m.start()+1,res[m.start():m.start()+3]) for m in re.finditer('(?=Q.W)',res)] or 'none')
    for i in ff:
        for off,lab in ((0,'F1'),(1,'F2')):
            c=cm[i+off]
            allc=collections.Counter(aln[n][c] for n in aln if meta[n]['phylum']!='outgroup')
            muc=collections.Counter(aln[n][c] for n in aln if meta[n]['phylum']=='Mucoromycota')
            mor=collections.Counter(aln[n][c] for n in aln if meta[n]['phylum']=='Mortierellomycota')
            print(f'   column {c+1} ({lab}, residue {i+off+1}): F in {allc["F"]}/{sum(allc.values())} non-outgroup domains; Mucorales {muc["F"]}/{sum(muc.values())}; Mortierellomycota {mor["F"]}/{sum(mor.values())}; gap {allc["-"]}')
        c0,c1=cm[i],cm[i+1]
        ffn=[n for n in aln if aln[n][c0]=='F' and aln[n][c1]=='F']
        by=collections.Counter(('G%d'%pos(n) if pos(n) else meta[n]['phylum'][:4]) for n in ffn)
        print('   domains with FF at both columns:',len(ffn),'; by position/phylum:',dict(by))
