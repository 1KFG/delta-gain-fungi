#!/usr/bin/env python3.12
"""Apply the outgroup rule of docs/superpowers/notes/2026-11-29-pks-ks-tree-rules.md section 1.
Usage: select_outgroups.py uniprot_hits.tsv ks_cut.coords.tsv out_table.tsv [--min-ks 167.3] [--n 5]"""
import csv, sys
hits_tsv, coords, out = sys.argv[1:4]
min_ks = 167.3; n = 5
rows = list(csv.DictReader(open(hits_tsv), delimiter="\t"))
sc = {r["protein_id"]: r for r in csv.DictReader(open(coords), delimiter="\t")}
rows = [r for r in rows if r["Entry"] != "Q0C8M3"]
rows.sort(key=lambda r: (-float(r["Annotation"]), r["Entry"]))
taken = 0
with open(out, "w") as fo:
    fo.write("rank\taccession\tannotation_score\torganism\tlength\tbest_ks_score\tbest_ksc_score\tn_ks_hits\tdecision\n")
    for i, r in enumerate(rows, 1):
        c = sc.get(r["Entry"])
        if taken >= n:
            dec = "not_needed"
        elif c is None:
            dec = "skipped_no_KS_or_KS_C_hit"
        elif float(c["best_ks_score"]) < min_ks:
            dec = f"skipped_KS_below_{min_ks}"
        else:
            dec = "TAKEN"; taken += 1
        fo.write("\t".join([str(i), r["Entry"], r["Annotation"], r["Organism"], r["Length"],
                            c["best_ks_score"] if c else "", c["best_ksc_score"] if c else "", c["n_ks_hits"] if c else "", dec]) + "\n")
