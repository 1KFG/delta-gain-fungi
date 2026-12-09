#!/usr/bin/env python3
"""Map annotation directories to BFD genome IDs for the genomes that have no gene_info rows.

Each funannotate predict log records its BFD genome ID (`funannotate predict --name <ID>`). This script reads
that line for every annotation directory whose name starts with the species name of a no-gene_info genome,
then reports which of the 254 IDs have an annotation directory, and whether predicted proteins exist.
Outputs: results/no_gene_info_annotation_map.tsv (genome, dir, predict_results, proteins_file)
Run: python3 scripts/annotation_dirs_for_no_gene_info.py
"""
import csv
import glob
import os
import re

import duckdb

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
RES = os.path.join(ROOT, "results")
GA = "/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/genome_annotation"
NAME = re.compile(r"funannotate predict --name (\S+)")


def main():
    c = duckdb.connect()
    rows = c.sql(f"""SELECT genome, species FROM read_csv('{RES}/genome_table.tsv', delim='\\t', header=true, all_varchar=true)
                     WHERE has_bfd_genes='false'""").fetchall()
    species = {(sp or "").replace(" ", "_"): g for g, sp in rows if sp}
    ids = {g for g, _ in rows}
    out = []
    seen = set()
    for d in sorted(os.listdir(GA)):
        hit = [k for k in species if k and (d == k or d.startswith(k + "_"))]
        if not hit:
            continue
        logs = glob.glob(os.path.join(GA, d, "logfiles", "funannotate-predict.log"))
        gid = None
        if logs:
            with open(logs[0], errors="replace") as fh:
                for line in fh:
                    m = NAME.search(line)
                    if m:
                        gid = m.group(1)
                        break
        pr = os.path.join(GA, d, "predict_results")
        prot = ""
        if os.path.isdir(pr):
            p = [f for f in os.listdir(pr) if f.endswith(".proteins.fa.gz")]
            prot = p[0] if p else ""
        out.append({"genome": gid or "", "dir": d, "predict_results": "yes" if os.path.isdir(pr) else "no",
                    "proteins_file": prot, "in_no_gene_info_list": gid in ids if gid else False})
        if gid in ids:
            seen.add(gid)
    with open(os.path.join(RES, "no_gene_info_annotation_map.tsv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(out[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(out)
    print(f"no-gene_info genomes: {len(ids)}; annotation directories checked: {len(out)}")
    print(f"genomes with a matching annotation directory (by funannotate --name): {len(seen)}")
    with_prot = {r["genome"] for r in out if r["genome"] in ids and r["proteins_file"]}
    print(f"of those, with predicted proteins: {len(with_prot)}")


if __name__ == "__main__":
    main()
