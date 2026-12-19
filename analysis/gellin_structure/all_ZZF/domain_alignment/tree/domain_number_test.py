#!/usr/bin/env python3
"""Does the nearest domain (patristic distance, other proteins only) have the same domain number? Null: domain numbers shuffled among tips.
Usage: domain_number_test.py tree.nwk"""
import sys, random, itertools, collections
from Bio import Phylo
D='/bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi/analysis/gellin_structure/all_ZZF/domain_alignment/tree/'
idx={}
for l in open(D+'domain_index.tsv'):
    f=l.rstrip('\n').split('\t')
    if f[0]!='tip': idx[f[0]]=(f[1],int(f[4]),int(f[5]))
t=Phylo.read(sys.argv[1],'newick'); tips=t.get_terminals(); names=[x.name for x in tips]
assert set(names)<=set(idx),"unknown tip"
missing=sorted(set(idx)-set(names)); print("tips absent from tree (identical sequence removed by IQ-TREE):",missing)
# patristic distance matrix via root paths
par={};
def walk(c,p,d):
    par[c]=(p,c.branch_length or 0.0)
    for k in c.clades: walk(k,c,d)
walk(t.root,None,0)
def path(n):
    out={};d=0.0;c=n
    while c is not None:
        out[c]=d; p,b=par[c]; d+=b; c=p
    return out
paths={x.name:path(x) for x in tips}
def dist(a,b):
    pa,pb=paths[a],paths[b]; best=1e18
    for n,d in pa.items():
        if n in pb: best=min(best,d+pb[n])
    return best
genus=lambda n:n.split('_at_')[0].split('_')[2]
def run(skip_genus):
    nn={}
    for a in names:
        c=[(dist(a,b),b) for b in names if idx[b][0]!=idx[a][0] and not (skip_genus and genus(a)==genus(b))]
        nn[a]=min(c)[1]
    return nn
def report(label,skip):
    nn=run(skip)
    stat=lambda num: sum(num[a]==num[nn[a]] for a in names)
    num={a:idx[a][1] for a in names}; obs=stat(num)
    fromend={a:idx[a][2]-idx[a][1]+1 for a in names}; obs_end=stat(fromend)
    random.seed(1); lab=[num[a] for a in names]; vals=[]
    for _ in range(1000):
        random.shuffle(lab); vals.append(stat(dict(zip(names,lab))))
    vals.sort()
    print(f"[{label}] tips {len(names)}; nearest neighbour has the same N-terminal domain number: {obs} ({obs/len(names):.3f}); null median {vals[500]} ({vals[500]/len(names):.3f}), 95th pct {vals[950]}; permutations >= observed {sum(v>=obs for v in vals)}/1000; same number from the C-terminal end: {obs_end} ({obs_end/len(names):.3f})")
    diag=collections.Counter(num[a] for a in names if num[a]==num[nn[a]]); tot=collections.Counter(num.values())
    print('   same-number neighbours / tips, by domain number:',{k:f"{diag[k]}/{tot[k]}" for k in sorted(tot)})
report('any other protein',False)
report('other genera only',True)
