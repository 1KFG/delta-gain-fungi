"""Re-root test of the run 2 ML tree: for several roots and for the unrooted tree, size of the clade (or bipartition side) holding the 12 refs, and whether the Mortierellomycetes and Chytridiomycetes subclades are in it. Run from analysis/pathway_census. Prints only."""
import copy, duckdb
from collections import Counter
from Bio import Phylo
R="results/step5/melanin_laccase/laccase_agaricomycotina/"
SP="/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/tables/species.parquet"
sp=duckdb.connect().execute(f"SELECT LOCUSTAG l, CLASS c FROM read_parquet('{SP}')").df().set_index("l").c.to_dict()
cls=lambda l: sp.get(l.split("_")[0],"nonBFD")
T0=Phylo.read(R+"ref.raxml.bestTree","newick")
ref12=[l[1:].split()[0] for l in open("results/step5/laccase_inputs/tree/refs_noncryptococcus.faa") if l.startswith(">")]
aao=['Q40588','P14133','P37064']; asc=['G2WR51','Q0UHZ8','A0A0B2WJN5']; cry=['Q55P57','J9VY90','J9VQZ4']
rt=Phylo.read(R+"ref.rooted.nwk","newick")
side=[c for c in rt.root.clades if len(c.get_terminals())==123][0]
S123={x.name for x in side.get_terminals()}
M={l for l in S123 if cls(l)=="Mortierellomycetes"}; C={l for l in S123 if cls(l)=="Chytridiomycetes"}
names={x.name for x in T0.get_terminals()}
print("Mort7 clade members:",len(M),"Chy3:",len(C))
def report(label,t):
    m=t.common_ancestor(ref12); L={x.name for x in m.get_terminals()}
    cm=t.common_ancestor(cry); CL={x.name for x in cm.get_terminals()}
    print(f"{label:28s} refs-MRCA={len(L):4d} AgarOnly={all(cls(x) in ('Agaricomycetes','nonBFD') for x in L)}  Mort7 inside={len(M&L)}/7  Chy3 inside={len(C&L)}/3  refs-clade has non-ref/decoy/outgroup labelled: {sorted(l for l in L if l in aao+asc+cry+['P38993','Q8LPL3','Q4WZB4','Q0CCX6'])}")
for label,ids in [("outgroup=AAO3",aao),("outgroup=asc3",asc),("outgroup=all6",aao+asc),("outgroup=AAO3+Q8LPL3",aao+['Q8LPL3']),("outgroup=Fet3",['P38993']),("outgroup=Cry3",cry)]:
    t=copy.deepcopy(T0)
    try:
        t.root_with_outgroup(t.common_ancestor(ids)); report(label,t)
    except Exception as e: print(label,"fail",e)
# midpoint
t=copy.deepcopy(T0); t.root_at_midpoint(); report("midpoint",t)
# unrooted smallest bipartition with all 12 refs
best=None
for cl in T0.find_clades():
    if cl is T0.root: continue
    s={x.name for x in cl.get_terminals()}
    for sd in (s,names-s):
        if set(ref12)<=sd and (best is None or len(sd)<len(best)): best=sd
print("unrooted: smallest bipartition side holding all 12 refs:",len(best),"Mort7 in:",len(M&best),"Chy3 in:",len(C&best),"labelled other:",sorted(l for l in best if l in aao+asc+cry+['P38993','Q8LPL3','Q4WZB4','Q0CCX6']))
# where plant AAO sit relative to the stored root
for g,ids in [("AAO3",aao),("asc3",asc),("decoys",['P38993','Q8LPL3','Q4WZB4','Q0CCX6'])]:
    m=rt.common_ancestor(ids); print(g,"MRCA size in stored rooted tree:",len(m.get_terminals()),"on 195 side" if set(ids)<=({x.name for x in rt.get_terminals()}-S123) else "")
