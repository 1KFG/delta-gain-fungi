"""Run 2 tree regions of the laccase_agaricomycotina target: which placements fall in the refs-only clade, the Mortierellomycetes subclade or the Chytridiomycetes subclade (best placement edge, epa-ng jplace). Run from analysis/pathway_census. Writes tables/target_by_tree_region.tsv."""
import gzip, json, re, io, duckdb, pandas as pd
from collections import Counter
from Bio import Phylo
R="results/step5/melanin_laccase/laccase_agaricomycotina/"
SP="/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/tables/species.parquet"
sp=duckdb.connect().execute(f"SELECT LOCUSTAG l, CLASS c FROM read_parquet('{SP}')").df().set_index("l").c.to_dict()
cls=lambda l: sp.get(l.split("_")[0],"nonBFD")
J=json.load(gzip.open(R+"epa_result.jplace.gz"))
# internal nodes: ")" + ":len{n}" -> ")E<n>:len"; leaves: name:len{n}
tree=J["tree"]; leafedge={}
def leaf(m): leafedge[m.group(1)]=int(m.group(3)); return f"{m.group(1)}{m.group(2)}"
tree=re.sub(r"([A-Za-z0-9_\-\.]+)(:[0-9.eE\-]+)\{(\d+)\}(?=[,)])",leaf,tree)
tree=re.sub(r"\)(:[0-9.eE\-]+)\{(\d+)\}",lambda m:f")E{m.group(2)}{m.group(1)}",tree)
tree=re.sub(r"\{\d+\};?$",";",tree)
t=Phylo.read(io.StringIO(tree),"newick")
allL=set(x.name for x in t.get_terminals()); print("jplace leaves",len(allL))
edge_below={}
for n in t.get_nonterminals():
    if n.name and n.name.startswith("E"): edge_below[int(n.name[1:])]=frozenset(x.name for x in n.get_terminals())
for l,e in leafedge.items(): edge_below[e]=frozenset([l])
# regions defined on the rooted tree
rt=Phylo.read(R+"ref.rooted.nwk","newick")
ref12=[l[1:].split()[0] for l in open("results/step5/laccase_inputs/tree/refs_noncryptococcus.faa") if l.startswith(">")]
S104=frozenset(x.name for x in rt.common_ancestor(ref12).get_terminals())
side=[c for c in rt.root.clades if len(c.get_terminals())==123][0]
S123=frozenset(x.name for x in side.get_terminals())
M=frozenset(l for l in S123 if cls(l)=="Mortierellomycetes"); C=frozenset(l for l in S123 if cls(l)=="Chytridiomycetes")
print(len(S104),len(S123),len(M),len(C))
# subclade check: is M a clade, C a clade in the jplace tree
print("M clade?",M in edge_below.values() or (allL-M) in edge_below.values(),"C clade?",C in edge_below.values() or (allL-C) in edge_below.values())
def region(e):
    A=edge_below[e]; B=allL-A
    out=[]
    for name,X in [("refsMRCA104",S104),("Mort7",M),("Chy3",C),("target123",S123)]:
        if A<=X or B<=X: out.append(name)
    return out
pd_=pd.read_csv(R+"placements_detail.tsv",sep="\t"); tgt=set(pd_[pd_.clade_call=="target"].protein_id)
pl={n:p["p"][0] for p in J["placements"] for n in p["n"]}
rows=[]
for pid in tgt:
    e=pl[pid][0]; rows.append((pid,cls(pid),e,pl[pid][2],tuple(region(e))))
df=pd.DataFrame(rows,columns=["protein","class","edge","lwr","regions"])
df["tier"]=df.regions.map(lambda r:"in refs-MRCA clade (104 leaves)" if "refsMRCA104" in r else ("Mortierellomycetes subclade" if "Mort7" in r else ("Chytridiomycetes subclade" if "Chy3" in r else ("other part of 123 side" if "target123" in r else "edge spans root/outside"))))
print(df.groupby("tier").size()); print(pd.crosstab(df["class"].where(df["class"].isin(["Agaricomycetes","Chytridiomycetes","Mortierellomycetes"]),"other"),df.tier))
df.assign(cls3=df["class"].where(df["class"].isin(["Agaricomycetes","Chytridiomycetes","Mortierellomycetes"]),"other")).groupby(["tier","cls3"]).size().rename("target_proteins").reset_index().to_csv("candidate_search/laccase/tables/target_by_tree_region.tsv",sep="\t",index=False)
