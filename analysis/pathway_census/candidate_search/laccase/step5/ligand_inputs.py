#!/usr/bin/env python3.12
"""Write queries.faa and groups.tsv in $SCRATCH_LT for ligand_check.py: the 19 Chytridiomycetes and 16 Mortierellomycetes target proteins, the 500 other-side Chytridiomycetes and Mortierellomycetes proteins, 30 random Agaricomycete target proteins (seed 1), the 6 target proteins of other classes. Sequences are the domain extracts (domains.faa). Run from analysis/pathway_census."""
import os, pandas as pd, duckdb
from Bio import SeqIO
R = "results/step5/melanin_laccase/laccase_agaricomycotina/"; S = os.environ["SCRATCH_LT"] + "/"
p = pd.read_csv(R + "placements_detail.tsv", sep="\t")
sp = duckdb.connect().execute("SELECT LOCUSTAG l, CLASS c FROM read_parquet('/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/tables/species.parquet')").df().set_index("l").c.to_dict()
p["cls"] = p.protein_id.str.split("_").str[0].map(sp)
cm = p.cls.isin(["Chytridiomycetes", "Mortierellomycetes"]); t = p.clade_call == "target"
groups = {"target_Chy": p[t & (p.cls == "Chytridiomycetes")], "target_Mort": p[t & (p.cls == "Mortierellomycetes")], "otherside_ChyMort": p[(p.clade_call == "decoy") & cm],
          "agarico_target_sample": p[t & (p.cls == "Agaricomycetes")].sample(30, random_state=1), "target_other_class": p[t & ~p.cls.isin(["Chytridiomycetes", "Mortierellomycetes", "Agaricomycetes"])]}
want = {x: g for g, d in groups.items() for x in d.protein_id}
SeqIO.write([r for r in SeqIO.parse(R + "domains.faa", "fasta") if r.id in want], S + "queries.faa", "fasta")
pd.Series(want).rename("group").to_csv(S + "groups.tsv", sep="\t")
