import sys,csv
from Bio import Phylo
D=sys.argv[1]
role={r['label']:(r['our_clade'],r['role']) for r in csv.DictReader(open(D+'/clade_members.tsv'),delimiter='\t')}
t=Phylo.read(D+'/ref.raxml.bestTree','newick')
aao=['Q40588','P14133','P37064']; asc=['G2WR51','Q0UHZ8','A0A0B2WJN5']
refs=[l for l,(c,r) in role.items() if r=='reference']
cry=['Q55P57','J9VY90','J9VQZ4']
def mrca(ids):
    m=t.common_ancestor(ids); return m, [x.name for x in m.get_terminals()]
for name,ids in [('AAO3',aao),('asco3',asc),('all6',aao+asc),('refs10',refs),('cry3',cry),('plants+asco',aao+asc)]:
    m,l=mrca(ids); print(name,'unrooted-tree MRCA size',len(l))
# root by AAO: size of smallest side containing the 3 AAO over all branches
import itertools
names={c.name for c in t.get_terminals()}
for nm,ids in [('AAO3',aao),('all6',aao+asc)]:
    best=None
    for cl in t.find_clades():
        if cl is t.root: continue
        s={x.name for x in cl.get_terminals()}
        for side in (s,names-s):
            if set(ids)<=side and (best is None or len(side)<best[0]): best=(len(side),sorted(side&set(ids)))
    print(nm,'smallest bipartition side with all:',best[0])
print('--- rooted on plant AAO clade')
t.root_with_outgroup(t.common_ancestor(aao))
for name,ids in [('refs10',refs),('cry3',cry),('refs10+cry3',refs+cry),('asco3',asc)]:
    m=t.common_ancestor(ids); l=[x.name for x in m.get_terminals()]
    from collections import Counter
    print(name,len(l),dict(Counter(role.get(x,('?','?'))[1] for x in l)))
# clade of refs10 + whether its sister is cry
m=t.common_ancestor(refs); 
path=t.get_path(m); par=path[-2] if len(path)>1 else t.root
sis=[c for c in par.clades if c is not m]
print('sister of refs10 clade size',[len(c.get_terminals()) for c in sis])
mc=t.common_ancestor(cry); path=t.get_path(mc); par=path[-2] if len(path)>1 else t.root
print('sister of cry3 clade size',[len(c.get_terminals()) for c in par.clades if c is not mc])
# does root choice change stored target side?
tgt={l for l,(c,r) in role.items() if c=='target'}
print('stored target',len(tgt),'is a clade in rooted tree:', len(m.get_terminals())==len(tgt) and {x.name for x in m.get_terminals()}==tgt)
Phylo.write(t,D+'/ref.rooted_AAO.nwk','newick')
