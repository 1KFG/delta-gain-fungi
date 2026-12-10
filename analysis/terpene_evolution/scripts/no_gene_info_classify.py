#!/usr/bin/env python3
"""Classify the 254 genomes with no gene_info rows by what the BFD records show.

Classes (evidence in brackets):
  A replaced_or_withdrawn  : NCBI assembly suppressed (EBC_share genomes_v5 status_note) and an annotation directory with proteins exists
  B annotation_load        : annotation directory with predicted proteins, not suppressed (load into BFD tables)
  C annotation_failed      : annotation directory without proteins (funannotate-predict.log names the failure)
  D annotation_needed      : assembly present in BFD (asm_stats contig count > 0), no annotation directory
  E no_assembly           : no assembly in BFD (contig count 0 or missing), no annotation directory
Inputs: results/genome_table.tsv, results/no_gene_info_annotation_map.tsv, genomes_v5 (EBC_share), logs.
Output: results/no_gene_info_classes.tsv (genome, species, phylum, class, failure_reason, suppressed, contig_count)
Run: python3 scripts/no_gene_info_classify.py
"""
import csv
import os

import duckdb

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
RES = os.path.join(ROOT, "results")
GA = "/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/genome_annotation"
V5 = "/bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi/EBC_share/antismash_v5_20261127/genomes_v5.tsv.gz"


def failure_reason(dirname):
    path = os.path.join(GA, dirname, "logfiles", "funannotate-predict.log")
    if not os.path.exists(path):
        return "no predict log"
    lines = [l.strip() for l in open(path, errors="replace") if l.strip()]
    for l in lines:
        if "Not enough gene models" in l:
            return "Augustus training: fewer than 30 gene models"
    err = [l for l in lines if "Traceback" in l or "ERROR" in l]
    return ("error: " + err[-1][:120]) if err else "predict incomplete (no error line)"


def main():
    c = duckdb.connect()
    gt = c.sql(f"""SELECT genome, species, phylum, class, contig_count FROM read_csv('{RES}/genome_table.tsv',
                   delim='\\t', header=true, all_varchar=true) WHERE has_bfd_genes='false'""").fetchall()
    v5 = {r[0]: r[1] or "" for r in c.sql(f"SELECT genome, status_note FROM read_csv('{V5}', delim='\\t', header=true, all_varchar=true)").fetchall()}
    mp = {r["genome"]: r for r in csv.DictReader(open(os.path.join(RES, "no_gene_info_annotation_map.tsv")), delimiter="\t") if r["genome"]}
    out = []
    counts = {}
    for g, sp, ph, cl, cc in gt:
        suppressed = "suppressed" in v5.get(g, "")
        m = mp.get(g)
        if m and m["proteins_file"]:
            cls = "A_replaced_or_withdrawn" if suppressed else "B_annotation_load"
            reason = ""
        elif m:
            cls = "C_annotation_failed"
            reason = failure_reason(m["dir"])
        elif cc not in ("", None) and int(cc) > 0:
            cls = "D_annotation_needed"
            reason = ""
        else:
            cls = "E_no_assembly"
            reason = ""
        counts[cls] = counts.get(cls, 0) + 1
        out.append({"genome": g, "species": sp or "", "phylum": ph or "", "class": cl or "",
                    "class_code": cls, "failure_reason": reason, "suppressed": suppressed, "contig_count": cc or ""})
    with open(os.path.join(RES, "no_gene_info_classes.tsv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(out[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(out)
    for k in sorted(counts):
        print(k, counts[k])


if __name__ == "__main__":
    main()
