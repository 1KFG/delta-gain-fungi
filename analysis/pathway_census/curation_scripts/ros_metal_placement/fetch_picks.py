#!/usr/bin/env python3.12
"""Fetch the ROS candidate tree leaves (refs/antioxidant_ros/candidate_tree_leaves.tsv, mechanical, subfamily NOT checked)
from rest.uniprot.org for the steps given. Writes <out>/picks.faa and <out>/picks.tsv (accession, steps, phylum, organism,
protein name, length from the table, length fetched). Checks length equal to the table. Network."""
import csv, sys, urllib.request
from pathlib import Path
out = Path(sys.argv[1]); steps = set(sys.argv[2].split(","))
rows = [r for r in csv.DictReader(open("refs/antioxidant_ros/candidate_tree_leaves.tsv"), delimiter="\t") if r["step_id"] in steps and r["accession"]]
acc = {}
for r in rows:
    acc.setdefault(r["accession"], []).append(r)
out.mkdir(parents=True, exist_ok=True)
with open(out / "picks.faa", "w") as fa, open(out / "picks.tsv", "w") as ft:
    ft.write("accession\tsteps\tphylum\torganism\tprotein_name\tlength_table\tlength_fetched\tlength_equal\n")
    for a, rs in acc.items():
        req = urllib.request.Request(f"https://rest.uniprot.org/uniprotkb/{a}.fasta", headers={"User-Agent": "pathway-census-curation"})
        txt = urllib.request.urlopen(req, timeout=60).read().decode()
        seq = "".join(txt.splitlines()[1:])
        fa.write(f">{a}\n{seq}\n")
        r0 = rs[0]
        ft.write("\t".join([a, ",".join(sorted({x['step_id'] for x in rs})), r0["phylum"], r0["organism"], r0["protein_name"], r0["length"], str(len(seq)), str(len(seq) == int(r0["length"]))]) + "\n")
print(len(acc), "accessions")
