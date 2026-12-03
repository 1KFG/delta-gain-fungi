"""Bootstrap check (100 NNI trees of term b): frequency of the refs-only clade, the 123-leaf side and the Mortierellomycetes and Chytridiomycetes subclades; how often each shares the side of the 12 refs. Run from analysis/pathway_census. Prints only."""
import glob, io, duckdb
from collections import Counter
from Bio import Phylo
R="results/step5/melanin_laccase/laccase_agaricomycotina/"
SP="/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/tables/species.parquet"
sp=duckdb.connect().execute(f"SELECT LOCUSTAG l, CLASS c FROM read_parquet('{SP}')").df().set_index("l").c.to_dict()
cls=lambda l: sp.get(l.split("_")[0],"nonBFD")
rt=Phylo.read(R+"ref.rooted.nwk","newick")
ref12=[l[1:].split()[0] for l in open("results/step5/laccase_inputs/tree/refs_noncryptococcus.faa") if l.startswith(">")]
S104={x.name for x in rt.common_ancestor(ref12).get_terminals()}
side=[c for c in rt.root.clades if len(c.get_terminals())==123][0]
S123={x.name for x in side.get_terminals()}
M={l for l in S123 if cls(l)=="Mortierellomycetes"}; C={l for l in S123 if cls(l)=="Chytridiomycetes"}
ALL={x.name for x in rt.get_terminals()}
trees=[]
for f in sorted(glob.glob("results/step5/pigment_term_b/laccase_agaricomycotina/bootstrap_nni/*.bootstraps")):
    for line in open(f):
        if line.strip(): trees.append(Phylo.read(io.StringIO(line),"newick"))
print("bootstrap trees",len(trees))
def splits(t):
    S=set()
    for cl in t.get_nonterminals():
        s=frozenset(x.name for x in cl.get_terminals())
        if 1<len(s)<len(ALL)-1: S.add(min(s,ALL-s,key=lambda x:(len(x),sorted(x)[:3])) if False else s)
    return S
cnt=Counter(); smallest=Counter(); inside=Counter()
for t in trees:
    sp_=splits(t); full=set()
    for s in sp_: full.add(s); full.add(frozenset(ALL-s))
    for nm,X in [("S104 (12 refs + 92 Agaricomycete reps)",S104),("S123 side",S123),("Mort7",M),("Chy3",C)]:
        if frozenset(X) in full: cnt[nm]+=1
    # smallest bipartition side containing all 12 refs
    best=min((s for s in full if set(ref12)<=s),key=len)
    smallest[len(best)]+=1
    inside["Mort7 shares refs side (any)"]+=bool(M&best); inside["Chy3 shares refs side (any)"]+=bool(C&best)
    inside["refs-side contains all of Mort7"]+=M<=best; inside["refs-side contains all of Chy3"]+=C<=best
    inside["refs-side contains any of a labelled outgroup/decoy/cry"]+=bool(best&set(['Q40588','P14133','P37064','G2WR51','Q0UHZ8','A0A0B2WJN5','P38993','Q8LPL3','Q4WZB4','Q0CCX6','Q55P57','J9VY90','J9VQZ4']))
print("exact bipartition present in N of",len(trees),"bootstrap trees:"); [print("  ",k,v) for k,v in cnt.items()]
print("smallest side with all 12 refs: size distribution (top):",smallest.most_common(8))
print("per-tree flags:"); [print("  ",k,v) for k,v in inside.items()]
