#!/usr/bin/python3.12
"""Summarise the rarefaction trees (rarefy/t<n>.contree): for each Mucor position G1-G10, UFBoot of the smallest split side that holds all
of that position's leaves, and whether that side holds only those leaves (exact clade). Run from analysis/gellin_structure after rarefy/run.sh."""
import csv,glob,collections
from Bio import Phylo
meta={r['id']:r for r in csv.DictReader(open('tree9/domains.tsv'),delimiter='\t')}
tasks={r['task']:r for r in csv.DictReader(open('rarefy/tasks.tsv'),delimiter='\t')}
def pos(n):
    r=meta[n]; return int(r['idx']) if r['phylum']=='Mucoromycota' and r['n_in_protein']=='10' else None
out=[]
for n,t in tasks.items():
    f=f'rarefy/t{n}.contree'
    try: T=Phylo.read(f,'newick')
    except Exception: continue
    allL={x.name for x in T.get_terminals()}; sets=[(frozenset(c.get_terminals() and [x.name for x in c.get_terminals()]),c.confidence) for c in T.find_clades() if not c.is_terminal()]
    for k in range(1,11):
        g={x for x in allL if pos(x)==k}; best=None
        for S,cf in sets:
            for side in (S,frozenset(allL-S)):
                if g<=side and 0<len(side)<len(allL) and (best is None or len(side)<best[0]): best=(len(side),cf)
        out.append((int(t['k']),int(t['draw']),k,best[1],best[0]==len(g),len(g)))
with open('rarefy/support_by_k.tsv','w') as f:
    f.write('k_species\tdraw\tposition\tufboot\texact_clade\tn_leaves\n')
    for r in sorted(out): f.write('\t'.join(map(str,r))+'\n')
by=collections.defaultdict(list)
for k,d,p,u,ex,n in out: by[(k,p)].append((float(u) if u not in (None,'') else float('nan'),ex))
print('k_species  '+' '.join(f'G{p:<9d}' for p in range(1,11)))
for k in sorted({k for k,_ in by}):
    print(f'{k:<9d}  '+' '.join(('%s/%s'%('-'.join(str(int(u)) for u,_ in by[(k,p)]), ''.join('e' if ex else 'n' for _,ex in by[(k,p)]))).ljust(10) for p in range(1,11)))
print('cells: UFBoot per draw / e = exact clade, n = not exact (side holds other leaves)')
