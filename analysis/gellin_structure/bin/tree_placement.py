#!/usr/bin/python3.12
"""Where do the chytrid Gll domains sit in the Gll tree (report/rep_plus_crep.nwk)? Run from analysis/gellin_structure."""
import csv,collections
from Bio import Phylo
meta={r['id']:r for r in csv.DictReader(open('bfd/gll_domains_rep.tsv'),delimiter='\t')}
t=Phylo.read('report/rep_plus_crep.nwk','newick'); t.root_at_midpoint()
par={};dep={}
def walk(c,p,d):
    par[c]=p; dep[c]=d
    for k in c.clades: walk(k,c,d+(k.branch_length or 0))
walk(t.root,None,0)
leaves=t.get_terminals()
def anc(n):
    a=[]
    while n is not None: a.append(n); n=par[n]
    return a
A={l:anc(l) for l in leaves}
def pd(a,b):
    sa=set(A[a])
    for x in A[b]:
        if x in sa: return dep[a]+dep[b]-2*dep[x]
cr=sorted([l for l in leaves if l.name.startswith('Crep_')],key=lambda l:int(l.name.split('_d')[1].split('_')[0]))
oth=[l for l in leaves if not l.name.startswith('Crep_')]
pos=collections.defaultdict(list)
for o in oth:
    if meta[o.name]['n_gll_in_protein']=='10': pos[int(meta[o.name]['domain_index'])].append(o)
print('chytrid leaf; 5 nearest non-chytrid leaves (position, * = 8-domain Mortierellomycota); mean distance to each position G1..G10')
for c in cr:
    nn=sorted(oth,key=lambda o:pd(c,o))[:5]
    print(c.name,' '.join(meta[o.name]['domain_index']+('*' if meta[o.name]['n_gll_in_protein']=='8' else '') for o in nn),'|',*[f"{sum(pd(c,o) for o in pos[i])/len(pos[i]):.2f}" for i in range(1,11)])
