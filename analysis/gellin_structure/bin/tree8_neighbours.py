#!/usr/bin/python3.12
"""For each chytrid Gll domain: nearest leaves in the earlier 999-leaf tree (patristic) and top phmmer hits against all
992 earlier domains. Flags whether the neighbour's species is in the 293-domain sample. Run from analysis/gellin_structure."""
import csv,collections,subprocess
from Bio import Phylo,SeqIO
T=Phylo.read('report/rep_plus_crep.nwk','newick')
rep={r['id']:r for r in csv.DictReader(open('bfd/gll_domains_rep.tsv'),delimiter='\t')}
sampled={r['species'] for r in csv.DictReader(open('tree8/domains.tsv'),delimiter='\t')}
leaves={t.name:t for t in T.get_terminals()}
chy=sorted(n for n in leaves if n not in rep)
print('chytrid leaves in old tree:',chy)
def sp(n): return rep[n]['species'] if n in rep else '?'
print('\n== patristic nearest neighbours in the 999-leaf tree (top 6 each)')
for c in chy:
    d=sorted((T.distance(leaves[c],leaves[o]),o) for o in leaves if o!=c and o in rep)[:6]
    print(c); [print(f'   {x:.3f}  {o:38s} {rep[o]["phylum"][:4]} sampled={sp(o) in sampled}') for x,o in d]
# phmmer: all 8 chytrid domains vs all 992
ch={r.id:str(r.seq) for r in SeqIO.parse('tree8/domains.fa','fasta') if r.id.startswith('Cladochytrium')}
open('tree8/chy_q.fa','w').write(''.join(f'>{k}\n{v}\n' for k,v in ch.items()))
subprocess.run(['phmmer','--tblout','tree8/chy_vs_rep.tbl','-E','10','--noali','-o','/dev/null','tree8/chy_q.fa','bfd/gll_domains_rep.fa'],check=True)
hits=collections.defaultdict(list)
for l in open('tree8/chy_vs_rep.tbl'):
    if l[0]=='#':continue
    x=l.split(); hits[x[2]].append((float(x[5]),x[0]))
print('\n== phmmer top hits (bits) against the 992 earlier domains')
nonsamp=collections.Counter()
for q in sorted(hits):
    top=sorted(hits[q],reverse=True)[:8]; print(q)
    for b,o in top:
        print(f'   {b:6.1f} {o:38s} {rep[o]["phylum"][:4]} sampled={rep[o]["species"] in sampled}')
    best=top[0][0]
    # any unsampled species within 3 bits of the best sampled hit?
    sb=max((b for b,o in hits[q] if rep[o]['species'] in sampled),default=0)
    ub=[(b,o) for b,o in sorted(hits[q],reverse=True) if rep[o]['species'] not in sampled][:1]
    print(f'   best sampled-species hit {sb:.1f}; best unsampled-species hit',ub[0] if ub else None)
