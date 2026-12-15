#!/usr/bin/python3.12
"""Root the 293-domain Gll tree on the outgroup, relabel tips, report placement of the chytrid domains and the
monophyly of each Mucorales position, and draw tree8/gll8_tree.png. Run from analysis/gellin_structure."""
import csv,collections,itertools
from Bio import Phylo
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
T=Phylo.read('tree8/gll8.treefile','newick')
meta={r['id']:r for r in csv.DictReader(open('tree8/domains.tsv'),delimiter='\t')}
code={'Mucoromycota':'Muc','Mortierellomycota':'Mort','Chytridiomycota':'Chy','outgroup':'OUT'}
def label(i):
    r=meta[i]; sp=r['species'].split(' (')[0].split(); sp=sp[0][0]+'. '+sp[1] if len(sp)>1 else sp[0]
    prot=r['protein'].split('_')[-1].split('-')[0] if r['phylum']!='outgroup' else ''
    if r['phylum']=='Chytridiomycota': d='new' if r['idx']=='0' else f"{r['idx']}"
    else: d=r['idx']
    return f"{code[r['phylum']]} {sp} {prot} | {d}/{r['n_in_protein']}"
out=[t for t in T.get_terminals() if t.name.startswith('OUT_EparNG')]
print('outgroup leaves',len(out))
# root on the outgroup: if monophyletic, root at its MRCA branch; else root at the midpoint and report
mrca=T.common_ancestor(out); mono=len(mrca.get_terminals())==len(out)
print('outgroup monophyletic:',mono)
og=collections.Counter(meta[t.name]['phylum'] for t in mrca.get_terminals()); print('smallest clade containing all outgroup leaves:',dict(og))
if mono: T.root_with_outgroup(mrca)
else: T.root_at_midpoint()
T.ladderize()
# support
def sup(c): return c.confidence
# 1. Chytrid placement
leaves={t.name:t for t in T.get_terminals()}
def pos(n):
    r=meta[n]; return int(r['idx']) if r['phylum']=='Mucoromycota' and r['n_in_protein']=='10' else None
chy=[n for n in leaves if n.startswith('Cladochytrium')]
print('\nchytrid domain: sister clade composition (smallest clade with other-species leaves) and support')
for n in sorted(chy):
    path=T.get_path(leaves[n])
    for c in reversed(path[:-1]):
        others=[t.name for t in c.get_terminals() if not t.name.startswith('Cladochytrium')]
        if others: break
    ph=collections.Counter(meta[o]['phylum'] for o in others)
    ps=collections.Counter(pos(o) for o in others if pos(o))
    near=min(((T.distance(leaves[n],leaves[o]),o) for o in leaves if o!=n and not o.startswith('Cladochytrium') and not o.startswith('OUT')))
    print(f"{n:42s} sister clade n={len(others):3d} support={sup(c)} phyla={dict(ph)} Mucorales positions={dict(sorted(ps.items()))} | nearest leaf {near[1]} (pos {pos(near[1])}) dist {near[0]:.3f}")
# 2. position monophyly among 10-domain Mucorales proteins
print('\nMucorales position clades (10-domain proteins only): is each position G1..G10 monophyletic?')
mu=[n for n in leaves if pos(n)]
rows=[]
for k in range(1,11):
    s=[n for n in mu if pos(n)==k]; m=T.common_ancestor([leaves[n] for n in s]); allt=[t.name for t in m.get_terminals()]
    foreign=[x for x in allt if x not in s]
    rows.append((k,len(s),len(allt),len(foreign),sup(m)))
    fc=collections.Counter((meta[x]['phylum'][:4]+('' if not pos(x) else ' G%d'%pos(x))) for x in foreign)
    print(f' G{k}: {len(s)} leaves; smallest clade containing them has {len(allt)} leaves ({len(foreign)} not G{k}); support {sup(m)}; foreign: {dict(fc)}')
with open('tree8/position_monophyly.tsv','w') as f:
    f.write('position\tn_leaves\tclade_size\tforeign_in_clade\tsupport\n'); [f.write('\t'.join(map(str,r))+'\n') for r in rows]
# 3. plot
colp={'Mucoromycota':'#444444','Mortierellomycota':'#009E73','Chytridiomycota':'#D55E00','outgroup':'#0072B2'}
fig=plt.figure(figsize=(11,max(14,len(leaves)*0.11))); ax=fig.add_subplot(1,1,1)
for t in T.get_terminals(): t.name=label(t.name) if t.name in meta else t.name
orig={label(k):k for k in meta}
Phylo.draw(T,axes=ax,do_show=False,label_func=lambda c: c.name if c.is_terminal() else None,show_confidence=False)
for txt in ax.texts:
    k=orig.get(txt.get_text().strip()); 
    if k:
        r=meta[k]; txt.set_color(colp[r['phylum']]); txt.set_fontsize(4.5)
        if r['phylum']=='Chytridiomycota': txt.set_fontweight('bold'); txt.set_fontsize(7)
ax.set_xlabel('substitutions per site'); ax.set_ylabel('')
ax.set_title('Gll domains, 293 sampled; outgroup-rooted ML (IQ-TREE, UFBoot 1000)\ngrey Mucorales, green Mortierellomycota, orange chytrid (bold), blue outgroup',fontsize=9)
plt.tight_layout(); plt.savefig('tree8/gll8_tree.png',dpi=170)
Phylo.write(T,'tree8/gll8_rooted_labelled.nwk','newick')
print('wrote figure')
