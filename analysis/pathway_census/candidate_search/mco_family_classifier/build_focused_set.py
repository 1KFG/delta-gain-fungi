"""Focused MCO set: focal Chytridiomycetes/Mortierellomycetes proteins plus the families that sit beside them in the dense tree.

Inputs: results/mco_dense_tree/dense.trim.faa and dense_set.tsv; the UFBoot consensus tree dense.contree.
Output: results/mco_focused_tree/focused.trim.faa and focused_set.tsv.
Sampling: all focal proteins; all labelled references of the families in the 136-leaf clade
(basidiomycete laccase, Fet3 ferroxidase, Cryptococcus laccase, ascomycete laccase) and of the outgroup families
(bacterial MCO, ceruloplasmin, ascorbate oxidase); 40 representative Agaricomycete/Geminibasidiomycete proteins from the 136-leaf clade (seed 20261204).
"""
import random, sys
import pandas as pd
from Bio import Phylo, SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
D = "results/mco_dense_tree/"
F = "results/mco_focused_tree/"
ds = pd.read_csv(D + "dense_set.tsv", sep="\t", dtype=str).fillna("").set_index("id")
t = Phylo.read(D + "dense.contree", "newick")
tips = {l.name: l for l in t.get_terminals()}
focal = [i for i in ds.index if ds.loc[i, "set"] == "focal"]
ref_fams = {"basidiomycete_laccase", "fungal_fet3_ferroxidase", "cryptococcus_laccase",
            "ascomycete_laccase", "bacterial_mco", "ceruloplasmin_type", "ascorbate_oxidase_plant"}
keep = set(focal)
keep |= {i for i in ds.index if ds.loc[i, "set"] == "ref" and ds.loc[i, "classifier_call_or_family"] in ref_fams}
# 136-leaf clade: MRCA of the target_other_class proteins that are in the tree (dense tree UFBoot consensus)
grp = pd.read_csv("candidate_search/laccase/tables/chy_mort_laccase_test.tsv", sep="\t", dtype=str).set_index("id")["group"]
other = [i for i in grp[grp == "target_other_class"].index if i in tips]
mrca = t.common_ancestor([tips[i] for i in other])
clade = [l.name for l in mrca.get_terminals()]
# choose the clade as the MRCA of the Chytridiomycetes focal set plus the Mortierellomycetes ones in the same clade
clade_ag = [i for i in clade if ds.loc[i, "set"] == "rep283" and ds.loc[i, "class"] in ("Agaricomycetes", "Geminibasidiomycetes")]
random.seed(20261204)
keep |= set(random.sample(clade_ag, min(40, len(clade_ag))))
seqs = list(SeqIO.parse(D + "dense.trim.faa", "fasta"))
sel = [r for r in seqs if r.id in keep]
# drop columns that are all gaps in the subset
import itertools
cols = [i for i in range(len(sel[0].seq)) if any(r.seq[i] != "-" for r in sel)]
out = [SeqRecord(Seq("".join(str(r.seq)[i] for i in cols)), id=r.id, description="") for r in sel]
SeqIO.write(out, F + "focused.trim.faa", "fasta")
rows = [(i, ds.loc[i, "set"], ds.loc[i, "class"], ds.loc[i, "classifier_call_or_family"]) for i in sorted(keep)]
pd.DataFrame(rows, columns=["id", "set", "class", "family_or_call"]).to_csv(F + "focused_set.tsv", sep="\t", index=False)
print("focal", len(focal), "refs", sum(ds.loc[i, "set"] == "ref" for i in keep), "reps", sum(ds.loc[i, "set"] == "rep283" for i in keep), "outgroup-nondikarya", sum(ds.loc[i, "set"] == "nondikarya_rep" for i in keep))
print("written", len(out), "sequences, columns", len(cols), "clade size", len(clade), "agaricomycete candidates", len(clade_ag))
