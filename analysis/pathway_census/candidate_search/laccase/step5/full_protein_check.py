#!/usr/bin/env python3.12
"""Full-length checks of laccase-family candidates (run from analysis/pathway_census; needs $SCRATCH_LT/full_queries.faa and groups.tsv from full_protein_inputs.py).
Per protein: length, T1 copper motif H-C-H (and the longer H-C-H-x3-H-x4-[LFMIVA]) by regex on the full sequence, SignalP positive (BFD signalp table, positives only), TMHMM helix count (BFD tmhmm table).
Writes $SCRATCH_LT/full_direct.tsv and prints counts per group and the Mortierellomycetes target rows."""
import os, re, duckdb, pandas as pd
from Bio import SeqIO
S = os.environ["SCRATCH_LT"] + "/"; T = "/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/tables/"
F = {r.id: str(r.seq) for r in SeqIO.parse(S + "full_queries.faa", "fasta")}
G = pd.read_csv(S + "groups.tsv", sep="\t", index_col=0).group.to_dict()
con = duckdb.connect(); con.register("ids", pd.DataFrame({"id": list(F)}))
sp = set(con.execute(f"SELECT protein_id FROM read_parquet('{T}signalp.signal_peptide.parquet') WHERE protein_id IN (SELECT id FROM ids)").df().protein_id)
tm = con.execute(f"SELECT protein_id id, PredHel h FROM read_parquet('{T}tmhmm.parquet') WHERE protein_id IN (SELECT id FROM ids)").df().set_index("id").h.to_dict()
T1 = re.compile(r"HCH.{3}H.{4}[LFMIVA]"); T1x = re.compile(r"HCH")
rows = []
for k, s in F.items():
    m = T1.search(s); mx = T1x.search(s)
    rows.append(dict(id=k, group=G[k], length=len(s), exact_T1_motif=bool(m), T1_core_HCH=bool(mx), T1_pos=(m.start() + 1 if m else (mx.start() + 1 if mx else None)), signalp=k in sp, tm_helices=tm.get(k), tail=s[-8:]))
d = pd.DataFrame(rows)
print(d.groupby("group").agg(n=("id", "size"), len_med=("length", "median"), len_min=("length", "min"), len_max=("length", "max"), T1_exact=("exact_T1_motif", "sum"), T1_HxCxH=("T1_core_HCH", "sum"), signalp=("signalp", "sum"), tm_ge1=("tm_helices", lambda x: (x.fillna(0) >= 1).sum())).to_string())
print(d[d.group == "target_Mort"].drop(columns=["group"]).to_string(index=False))
d.to_csv(S + "full_direct.tsv", sep="\t", index=False)
