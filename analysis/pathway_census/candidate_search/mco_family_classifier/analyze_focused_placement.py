import collections, pandas as pd
from Bio import Phylo
F = "results/mco_focused_tree/"
t = Phylo.read(F + "focused.treefile", "newick")
s = pd.read_csv(F + "focused_set.tsv", sep="\t", dtype=str).fillna("").set_index("id")
tips = t.get_terminals()
focal = [l.name for l in tips if s.loc[l.name, "set"] == "focal"]
refs = [l.name for l in tips if s.loc[l.name, "set"] == "ref"]
# smallest clade containing >=90% focal of one class
for cls in ["Chytridiomycetes", "Mortierellomycetes"]:
    ids = [i for i in focal if s.loc[i, "class"] == cls]
    m = t.common_ancestor([x for x in tips if x.name in ids])
    sub = [l.name for l in m.get_terminals()]
    comp = collections.Counter((s.loc[x, "set"] + ":" + (s.loc[x, "family_or_call"] or s.loc[x, "class"])) for x in sub)
    print(cls, "n", len(ids), "MRCA leaves", len(sub), "non-focal:", "; ".join(f"{k}={v}" for k, v in comp.most_common() if not k.startswith("focal")))
    print("   clade support", m.confidence)
# nearest reference family per focal protein
near = collections.Counter()
for f in focal:
    best = min(refs, key=lambda r: t.distance(f, r))
    near[(s.loc[f, "class"], s.loc[best, "family_or_call"])] += 1
for k, v in sorted(near.items()): print(k, v)
