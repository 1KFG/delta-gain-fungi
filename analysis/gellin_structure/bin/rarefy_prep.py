#!/usr/bin/python3.12
"""Rarefaction of Mucorales sampling for G1-G10 support. Run from analysis/gellin_structure.
Uses tree9/B.aln (hmmalign + trimal, 143 columns; columns are NOT re-trimmed per subset). Fixed taxa: 2 Mortierellomycota proteins, the
C. replicatum 013580 domains, the outgroup repeats and 6LCI. Variable taxa: k Mucorales species (one 10-domain protein per species), k = 4,6,8,12 x 3 draws, k = all x 1.
Writes rarefy/task_<n>.fa and rarefy/tasks.tsv (task, k, draw, species list)."""
import csv,random
from Bio import SeqIO
rows=list(csv.DictReader(open('tree9/domains.tsv'),delimiter='\t'))
aln={r.id:str(r.seq) for r in SeqIO.parse('tree9/B.aln','fasta')}
assert set(aln)==set(r['id'] for r in rows)
byprot={}
for r in rows: byprot.setdefault(r['protein'],[]).append(r)
sp={}   # species -> one 10-domain protein (smallest id)
for p,rs in sorted(byprot.items()):
    if rs[0]['phylum']=='Mucoromycota' and rs[0]['n_in_protein']=='10': sp.setdefault(rs[0]['species'],p)
FIX=['F124EEE6_001440-T1','F4317B24_009824-T1','F3B19FD7_013580-T1']
fixed=[r['id'] for r in rows if r['phylum']=='outgroup' or r['protein'].startswith('6LCI') or r['protein'] in FIX]
species=sorted(sp); print(len(species),'Mucorales species with a 10-domain protein')
tasks=[];n=0
for k,draws in ((4,3),(6,3),(8,3),(12,3),(len(species),1)):
    for d in range(1,draws+1):
        n+=1; rnd=random.Random(20261222+100*k+d); pick=sorted(rnd.sample(species,k)) if k<len(species) else species
        ids=fixed+[r['id'] for s in pick for r in byprot[sp[s]]]
        with open(f'rarefy/task_{n}.fa','w') as f:
            for i in ids: f.write(f'>{i}\n{aln[i]}\n')
        tasks.append((n,k,d,';'.join(pick),len(ids)))
with open('rarefy/tasks.tsv','w') as f:
    f.write('task\tk\tdraw\tn_domains\tspecies\n')
    for n,k,d,pk,m in tasks: f.write(f'{n}\t{k}\t{d}\t{m}\t{pk}\n')
print(len(tasks),'tasks; domains per task',[t[4] for t in tasks])
