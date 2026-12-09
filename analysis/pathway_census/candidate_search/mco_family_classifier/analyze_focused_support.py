import collections, pandas as pd
from Bio import Phylo
F = "results/mco_focused_tree/"
t = Phylo.read(F + "focused.contree", "newick")
s = pd.read_csv(F + "focused_set.tsv", sep="\t", dtype=str).fillna("").set_index("id")
tips = t.get_terminals()
for cls in ["Chytridiomycetes", "Mortierellomycetes"]:
    ids = [l for l in tips if s.loc[l.name, "set"] == "focal" and s.loc[l.name, "class"] == cls]
    m = t.common_ancestor(ids)
    sub = {l.name for l in m.get_terminals()}
    print(cls, "MRCA leaves", len(sub), "UFBoot", m.confidence, "non-focal in clade:", sum(1 for x in sub if s.loc[x, "set"] != "focal"))
