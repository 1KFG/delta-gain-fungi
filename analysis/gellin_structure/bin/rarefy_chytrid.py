#!/usr/bin/python3.12
"""For each rarefaction tree (rarefy/t<n>.contree) and each C. replicatum 013580 domain: the smallest clade that holds a Mucor G leaf, its UFBoot,
and the G positions in it. Writes rarefy/chytrid_by_k.tsv. Run from analysis/gellin_structure after rarefy/run.sh."""
import csv
from Bio import Phylo
meta={r['id']:r for r in csv.DictReader(open('tree9/domains.tsv'),delimiter='\t')}
tasks={r['task']:r for r in csv.DictReader(open('rarefy/tasks.tsv'),delimiter='\t')}
pos=lambda n:(int(meta[n]['idx']) if meta[n]['phylum']=='Mucoromycota' and meta[n]['n_in_protein']=='10' else None)
rows=[]
for n,t in tasks.items():
    T=Phylo.read(f'rarefy/t{n}.contree','newick'); L={x.name:x for x in T.get_terminals()}
    for name in sorted(x for x in L if x.startswith('Cladochytrium')):
        path=T.get_path(L[name])
        for a in reversed(path[:-1]):
            gs=sorted({pos(x.name) for x in a.get_terminals() if pos(x.name)})
            if gs: break
        d=name.split('|')[1].split('_')[0] if '|' in name else name
        rows.append((int(t['k']),int(t['draw']),meta[name]['idx'] if meta[name]['idx']!='0' else 'X',len(a.get_terminals()),a.confidence,','.join(f'G{g}' for g in gs)))
with open('rarefy/chytrid_by_k.tsv','w') as f:
    f.write('k_species\tdraw\tchytrid_domain\tclade_leaves\tufboot\tG_positions_in_clade\n')
    for r in sorted(rows): f.write('\t'.join(map(str,r))+'\n')
import collections
print('chytrid domain: UFBoot of the first clade with a Mucor G leaf, by k (draws joined by -); max UFBoot over all 13 trees')
best=collections.defaultdict(list); byk=collections.defaultdict(list)
for k,d,c,nl,u,g in rows: byk[(c,k)].append(float(u)); best[c].append(float(u))
ks=sorted({k for k,*_ in rows}); print('domain '+' '.join(f'k={k:<2d}' .ljust(14) for k in ks)+' max')
for c in sorted(best,key=lambda x:(x=='X',x)):
    print(f'd{c:<5s} '+' '.join(('-'.join(str(int(u)) for u in byk[(c,k)])).ljust(14) for k in ks)+f' {int(max(best[c]))}')
