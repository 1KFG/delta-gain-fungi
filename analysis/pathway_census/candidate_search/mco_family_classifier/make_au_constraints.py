"""Constraint trees for AU testing on the focused set.

Each alternative forces one clade: all focal Chytridiomycetes and Mortierellomycetes proteins plus one labelled family.
Other taxa stay in a multifurcating root polytomy, so each constraint only fixes that one monophyly.
  H_basidio : focal + basidiomycete laccase references (Agaricomycete laccase side)
  H_fet3    : focal + Fet3 ferroxidase references
  H_asco    : focal + ascomycete laccase references
  H_cryp    : focal + Cryptococcus laccase references
Output: results/mco_focused_tree/constraints/*.nwk and trees_for_au.nwk (ML tree is added by the AU step).
"""
import os
import pandas as pd
F = "results/mco_focused_tree/"
s = pd.read_csv(F + "focused_set.tsv", sep="\t", dtype=str).fillna("")
os.makedirs(F + "constraints", exist_ok=True)
focal = list(s.loc[s.set == "focal", "id"])
alts = {
    "H_basidio": "basidiomycete_laccase",
    "H_fet3": "fungal_fet3_ferroxidase",
    "H_asco": "ascomycete_laccase",
    "H_cryp": "cryptococcus_laccase",
}
ids = set(s.id)
for name, fam in alts.items():
    grp = list(s.loc[(s.set == "ref") & (s.family_or_call == fam), "id"])
    clade = focal + grp
    rest = [i for i in s.id if i not in set(clade)]
    nwk = "(" + "(" + ",".join(clade) + ")," + ",".join(rest) + ");"
    open(F + f"constraints/{name}.nwk", "w").write(nwk + "\n")
    print(name, "clade", len(clade), "rest", len(rest))
