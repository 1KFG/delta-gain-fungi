#!/usr/bin/python3.12
"""Does each Gll position (G1..G10) form its own clade across species? Plots the tree coloured by domain index."""
import csv,collections,numpy as np
from Bio import Phylo
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
meta={r['id']:r for r in csv.DictReader(open('gll_domains_rep.tsv'),delimiter='\t')}
t=Phylo.read('gll_domains_rep.nwk','newick'); t.root_at_midpoint()
par={};dep={}
def walk(c,p,d):
    par[c]=p; dep[c]=d
    for k in c.clades: walk(k,c,d+(k.branch_length or 0))
walk(t.root,None,0)
leaves=t.get_terminals(); idx={l.name:i for i,l in enumerate(leaves)}
def anc(n):
    a=[]
    while n is not None: a.append(n); n=par[n]
    return a
A={l:anc(l) for l in leaves}
def pd(a,b):
    sa=set(A[a]); 
    for x in A[b]:
        if x in sa: return dep[a]+dep[b]-2*dep[x]
# nearest neighbour domain index, for 10-domain proteins
ten=[l for l in leaves if meta[l.name]['n_gll_in_protein']=='10']
same=0;nn_sp=0;tot=0;conf=collections.Counter()
for l in ten:
    best=None
    for m in ten:
        if m is l: continue
        d=pd(l,m)
        if best is None or d<best[0]: best=(d,m)
    tot+=1; i=meta[l.name]['domain_index']; j=meta[best[1].name]['domain_index']
    same+= i==j; conf[(i,j)]+=1
    nn_sp += meta[l.name]['species']==meta[best[1].name]['species']
print(f'10-domain leaves: {tot}; nearest neighbour has same domain index: {same} ({100*same/tot:.0f}%); same species: {nn_sp}')
rows=[]
for i in map(str,range(1,11)):
    tot_i=sum(v for (a,b),v in conf.items() if a==i); ok=conf[(i,i)]
    rows.append((i,tot_i,ok)); print(f'G{i}: {ok}/{tot_i} nearest neighbour is also G{i}')
# colour plot
cmap=plt.get_cmap('tab10'); fig=plt.figure(figsize=(10,40)); ax=fig.add_subplot(1,1,1)
Phylo.draw(t,axes=ax,do_show=False,label_func=lambda c:'',show_confidence=False)
# overlay coloured tip dots
ys={}
for i,l in enumerate(leaves): ys[l]=i+1
xs={l:dep[l] for l in leaves}
for l in leaves:
    m=meta[l.name]; col=cmap(int(m['domain_index'])-1) if m['n_gll_in_protein']=='10' else 'black'
    ax.plot(xs[l],ys[l],'o',ms=3,color=col)
ax.set_title('Gll domains (colour = position G1..G10 in 10-domain gellins; black = 8-domain Mortierellomycota)')
for i in range(10): ax.plot([],[],'o',color=cmap(i),label=f'G{i+1}')
ax.legend(loc='lower right'); fig.savefig('gll_tree.png',dpi=70,bbox_inches='tight')
