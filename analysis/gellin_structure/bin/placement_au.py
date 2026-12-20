#!/usr/bin/python3.12
"""AU tests of alternative placements for each chytrid Gll domain.
For one chytrid domain X at a time: prune X from the ML tree, regraft it on the stem edge of each Mucorales position clade
(G1..G10: the MRCA of the 10-domain Mucorales leaves of that position), the Mortierellomycota clade, the outgroup clade, and
back at its ML position. IQ-TREE then re-optimises branch lengths on each tree under a fixed model and reports the AU test.
usage: placement_au.py <tree9 dir> <alignment file> <ML treefile> <prefix> [threads]"""
import sys,csv,copy,subprocess,re,io,os
from Bio import Phylo
d,aln,tf,pfx=sys.argv[1:5]; thr=sys.argv[5] if len(sys.argv)>5 else '8'
meta={r['id']:r for r in csv.DictReader(open(f'{d}/domains.tsv'),delimiter='\t')}
def pos(n):
    r=meta[n]; return int(r['idx']) if r['phylum']=='Mucoromycota' and r['n_in_protein']=='10' else None
T0=Phylo.read(tf,'newick')
for c in T0.find_clades():
    c.confidence=None
    if not c.is_terminal(): c.name=None
chy=sorted(n.name for n in T0.get_terminals() if n.name.startswith('Cladochytrium'))
def parent_of(T,c):
    p=T.get_path(c); return (p[-2] if len(p)>1 else T.root)
def graft(T,x,target_leaves):
    """return a copy of T with leaf x moved to the stem edge of the MRCA of target_leaves"""
    T=copy.deepcopy(T); leaf=[t for t in T.get_terminals() if t.name==x][0]; bl=leaf.branch_length or 0.1
    T.prune(leaf)
    L={t.name:t for t in T.get_terminals()}
    # the tree is unrooted: find the smallest split side that holds all target leaves; if that side is a complement, re-root on it
    allL=set(L); tg=set(target_leaves); best=None
    for c in T.find_clades():
        if c.is_terminal(): continue
        S={t.name for t in c.get_terminals()}
        for side,kind in ((S,'clade'),(allL-S,'compl')):
            if tg<=side and 0<len(side)<len(allL) and (best is None or len(side)<best[0]): best=(len(side),kind,S)
    if best is None: return None
    if best[1]=='compl':
        T.root_with_outgroup(*[L[n] for n in best[2]]); L={t.name:t for t in T.get_terminals()}
    tgt=T.common_ancestor([L[n] for n in target_leaves]) if len(target_leaves)>1 else L[target_leaves[0]]
    if tgt==T.root: return None
    par=parent_of(T,tgt); i=par.clades.index(tgt)
    new=Phylo.BaseTree.Clade(branch_length=(tgt.branch_length or 0.1)/2); tgt.branch_length=(tgt.branch_length or 0.1)/2
    new.clades=[tgt,Phylo.BaseTree.Clade(branch_length=bl,name=x)]; par.clades[i]=new
    return T
def nwk(T):
    s=io.StringIO(); Phylo.write(T,s,'newick',plain=False); return s.getvalue().strip()
leaves=[t.name for t in T0.get_terminals()]
groups={f'G{k}':[n for n in leaves if pos(n)==k] for k in range(1,11)}
groups['Mort_clade']=[n for n in leaves if meta[n]['phylum']=='Mortierellomycota']
# 'Outgroup' is not a clade in the ML tree (E. parvispora domains sit inside the G6 clade), so no outgroup stem candidate is tested
out=[]
for x in chy:
    cands=[('ML',copy.deepcopy(T0))]
    for g,ls in groups.items():
        T=graft(T0,x,ls)
        if T is not None: cands.append((f'graft_{g}',T))
    tag=re.sub(r'[^A-Za-z0-9]','_',x)
    tf_=f'{d}/{pfx}_{tag}.cands.nwk'
    with open(tf_,'w') as fh: fh.write('\n'.join(nwk(T) for _,T in cands)+'\n')
    p=f'{d}/{pfx}_{tag}'
    if not os.path.exists(p+'.iqtree'): subprocess.run(['iqtree2','-s',aln,'-m','Q.yeast+R7','-z',tf_,'-n','0','-zb','10000','-au','-T',thr,'--prefix',p,'-seed','20261217','-redo'],check=True,stdout=subprocess.DEVNULL,stderr=subprocess.DEVNULL)
    txt=open(p+'.iqtree').read(); blk=txt[txt.index('USER TREES'):]
    rows=[]
    for l in blk.splitlines():
        t=l.replace('+',' ').replace(' - ',' ').split()
        if len(t)>=8 and t[0].isdigit() and re.match(r'-?\d+\.',t[1]):
            rows.append((int(t[0]),float(t[1]),float(t[2]),float(t[-1].rstrip('+-'))))
    print('\n==',x)
    for (i,ll,dl,au),(nm,_) in zip(rows,cands): print(f'  {nm:14s} logL {ll:12.2f}  deltaL {dl:8.2f}  p-AU {au:.4f}')
    out.append((x,[(nm,ll,dl,au) for (i,ll,dl,au),(nm,_) in zip(rows,cands)]))
with open(f'{d}/{pfx}_placement_au.tsv','w') as f:
    f.write('chytrid_domain\tplacement\tlogL\tdeltaL\tp_AU\n')
    for x,r in out:
        for nm,ll,dl,au in r: f.write(f'{x}\t{nm}\t{ll}\t{dl}\t{au}\n')
