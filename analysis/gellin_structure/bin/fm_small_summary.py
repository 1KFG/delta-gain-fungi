#!/usr/bin/python3.12
"""Summarise fm_small trees (fm.contree FoldMason, hm.contree hmmalign): G1-G10 support and, for each chytrid domain, its sister group and the first clade holding a Mucor G leaf.
Run from analysis/gellin_structure/fm_small."""
import csv,sys
from Bio import Phylo
meta={r['id']:r for r in csv.DictReader(open('../tree9/domains.tsv'),delimiter='\t')}
M={r['safe_id']:r['original_id'] for r in csv.DictReader(open('../fm401/id_map.tsv'),delimiter='\t')}
SH={'Cladochytrium_replicatum_002675':'Cr2675','Cladochytrium_replicatum_011026':'Cr1026','Nowakowskiella_JEL0078_006403':'Nw0078','Nowakowskiella_JEL0407_008053':'Nw0407'}
def info(n):
    if n not in M:
        p,d=n.split('__'); return dict(chy=True,g=None,lab=f"{SH[p]} {d.split('of')[0]}")
    r=meta[M[n]]; ph=r['phylum']
    if ph=='Chytridiomycota': return dict(chy=True,g=None,lab='Cr3580 d'+('X' if r['idx']=='0' else r['idx']))
    if ph=='Mucoromycota': return dict(chy=False,g=int(r['idx']),lab=f"G{r['idx']}")
    return dict(chy=False,g=None,lab={'Mortierellomycota':'Mort','outgroup':'OUT'}.get(ph,'ref'))
def comp(T,leaves):
    c={}; 
    for t in leaves:
        l=info(t.name)['lab']; l=l if not info(t.name)['chy'] else 'chy'; c[l]=c.get(l,0)+1
    return ' '.join(f'{k}x{v}' for k,v in sorted(c.items()))
for tag in ('fm','hm'):
    T=Phylo.read(f'{tag}.contree','newick'); L={t.name:t for t in T.get_terminals()}; allL=set(L)
    sets=[(frozenset(x.name for x in c.get_terminals()),c.confidence) for c in T.find_clades() if not c.is_terminal()]
    out=[]
    for k in range(1,11):
        g={n for n in allL if info(n)['g']==k}; best=None
        for S,cf in sets:
            for side in (S,frozenset(allL-S)):
                if g<=side and 0<len(side)<len(allL) and (best is None or len(side)<best[0]): best=(len(side),cf)
        out.append(f"G{k} {best[1]:.0f}{'e' if best[0]==len(g) else 'n'}")
    print(f'== {tag}: '+'; '.join(out))
    for n in sorted((x for x in allL if info(x)['chy']),key=lambda x:info(x)['lab']):
        path=T.get_path(L[n]); par=path[-2]
        sis=comp(T,[t for t in par.get_terminals() if t.name!=n])
        for a in reversed(path[:-1]):
            gs=sorted({info(t.name)['g'] for t in a.get_terminals() if info(t.name)['g']})
            if gs: break
        print(f"  {info(n)['lab']:<9s} sister UFB {par.confidence:>5}: {sis:<30s} | first clade with a G leaf: {len(a.get_terminals())} leaves, UFB {a.confidence}, {comp(T,a.get_terminals())}")
