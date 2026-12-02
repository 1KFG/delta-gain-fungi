#!/usr/bin/env python3.12
"""Where do the Fet3 (ferroxidase_fet3) leaves sit in a melanin multicopper oxidase tree? Read-only check of an existing run folder.
Usage: mco_check.py <run folder with ref.rooted.nwk and clade_members.tsv> <comma list of Fet3 accessions>"""
import csv, sys
sys.path.insert(0, "bin")
import step5_place as sp
upo = sp.load_upo()
run, fet = sys.argv[1], set(sys.argv[2].split(","))
role = {r["label"]: r["role"] for r in csv.DictReader(open(f"{run}/clade_members.tsv"), delimiter="\t")}
top = upo.parse_newick(open(f"{run}/ref.rooted.nwk").read())
leaves = {l.name for l in top.leaves()}
for i, n in enumerate(sp._nodes(top)[1:]):
    n.edge = i
sides = sp.all_sides(upo.edge_bipartitions(top))
present = fet & leaves
side = sp.mrca_side(sides, present)
print("fet3 leaves present", sorted(present), "absent", sorted(fet - leaves))
c = {}
for l in side:
    c.setdefault(role.get(l, "?"), []).append(l)
print("smallest side holding them:", len(side), "leaves;", {k: len(v) for k, v in c.items()})
print("labelled (non-representative) in that side:", sorted(l for l in side if role.get(l) != "representative"))
