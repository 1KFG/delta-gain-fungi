#!/usr/bin/env python3.12
"""Taxon set for the dense MCO tree. Run from analysis/pathway_census with mmseqs2 on PATH; env MCO_SET_OUT = output dir.
Sets: ref = 152 labelled reviewed sequences; focal = 42 Chytridiomycetes (19 target + 23 other-side) and 22 Mortierellomycetes proteins called basidiomycete laccase by the HMM classifier (owner choice 2026-12-03);
rep283 = the 283 cluster representatives of the run 2 laccase tree; nondikarya = MCO proteins (3 Pfam MCO domains) of all non-Ascomycota, non-Basidiomycota genomes, clustered with mmseqs2 at 50% identity and 80% coverage (one representative per cluster, focal and rep283 kept).
Writes dense_set.faa (id = UniProt accession or BFD protein id) and dense_set.tsv (id, set, phylum, class, order, species, classifier call)."""
import os, gzip, hashlib, subprocess, collections, duckdb, pandas as pd
from Bio import SeqIO
OUT = os.environ["MCO_SET_OUT"]; os.makedirs(OUT, exist_ok=True)
SEQDB = "/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/seqdb/proteins"
con = duckdb.connect()
sp = con.execute("SELECT LOCUSTAG locustag, PHYLUM p, CLASS c, \"ORDER\" o, SPECIES s FROM read_parquet('/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/tables/species.parquet')").df()
mco = con.execute("SELECT * FROM read_csv('candidate_search/laccase/tables/mco_proteins.tsv.gz',delim='\t',header=true)").df().merge(sp, on="locustag", how="left")
calls = pd.read_csv("candidate_search/mco_family_classifier/tables/classifier_calls_chy_mort.tsv", sep="\t")
calls["cls"] = calls["class"]
focal = calls[calls["class"].isin(["Chytridiomycetes", "Mortierellomycetes"]) & (calls.call == "basidiomycete_laccase")].id.tolist()
rep283 = [l.strip() for l in open("results/step5/melanin_laccase/laccase_agaricomycotina/rep_ids.txt") if l.strip()]
nd = mco[~mco.p.isin(["Ascomycota", "Basidiomycota"])].protein_id.tolist()
need = set(focal) | set(rep283) | set(nd)
by = collections.defaultdict(set)
for i in need: by[i.split("_")[0]].add(i)
seq = {}
for lt, want in by.items():
    f = f"{SEQDB}/{hashlib.sha1(lt.encode()).hexdigest()[:2]}/{lt}.proteins.fa.gz"
    try:
        for r in SeqIO.parse(gzip.open(f, "rt"), "fasta"):
            if r.id in want: seq[r.id] = str(r.seq).rstrip("*")
    except FileNotFoundError: pass
print("sequences fetched", len(seq), "of", len(need), "| focal", len(focal), "rep283", len(rep283), "non-Dikarya", len(nd))
with open(f"{OUT}/nondikarya.faa", "w") as o:
    for i in nd:
        if i in seq: o.write(f">{i}\n{seq[i]}\n")
subprocess.run(["mmseqs", "easy-cluster", f"{OUT}/nondikarya.faa", f"{OUT}/nd_clu", f"{OUT}/tmp", "--min-seq-id", "0.5", "-c", "0.8", "--cov-mode", "1", "--threads", "4"], check=True, capture_output=True)
reps = {l.split("\t")[0] for l in open(f"{OUT}/nd_clu_cluster.tsv")}
print("non-Dikarya cluster representatives (50% id)", len(reps))
rows = {}
for r in SeqIO.parse("results/mco_family_classifier/labelled_all.faa" if os.path.exists("results/mco_family_classifier/labelled_all.faa") else os.environ["MCO_LABELLED_ALL"], "fasta"): rows[r.id] = ("ref", str(r.seq))
for i in rep283: rows.setdefault(i, ("rep283", seq.get(i)))
for i in reps: rows.setdefault(i, ("nondikarya_rep", seq.get(i)))
for i in focal: rows[i] = ("focal", seq[i])
info = sp.set_index("locustag"); lab = pd.read_csv("candidate_search/mco_family_classifier/tables/labelled_sets.tsv", sep="\t").set_index("acc")
cl = calls.set_index("id").call.to_dict()
with open(f"{OUT}/dense_set.faa", "w") as o, open(f"{OUT}/dense_set.tsv", "w") as t:
    t.write("id\tset\tphylum\tclass\torder\tspecies\tclassifier_call_or_family\n")
    for i, (s, q) in rows.items():
        if q is None: continue
        o.write(f">{i}\n{q}\n")
        if s == "ref": t.write(f"{i}\tref\t\t\t\t{lab.organism.get(i, '')}\t{lab.family.get(i, '')}\n")
        else:
            lt = i.split("_")[0]
            r = info.loc[lt] if lt in info.index else None
            f = [r.p, r.c, r.o, r.s] if r is not None else ["", "", "", ""]
            t.write(f"{i}\t{s}\t" + "\t".join("" if x is None or x != x else str(x) for x in f) + f"\t{cl.get(i, '')}\n")
d = pd.read_csv(f"{OUT}/dense_set.tsv", sep="\t"); print("dense set", len(d)); print(d.groupby("set").size().to_string())
print(d[d.set != "ref"].groupby("phylum", dropna=False).size().sort_values(ascending=False).to_string())
