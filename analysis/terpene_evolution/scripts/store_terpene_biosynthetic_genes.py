#!/usr/bin/env python3
"""Biosynthetic genes in store terpene regions, with gene_kind and functions (antiSMASH 8.0.4 store).

For each store run, keeps the genes whose region has the exact token 'terpene' and whose gene_kind starts
with 'biosynthetic'. Source: antiSMASH store cds tables (locus_tag = BFD gene_id).
Output: results/store_terpene_biosynthetic_genes.tsv.gz (gene_id, genome, region, gene_kind, functions)
Run: python3 scripts/store_terpene_biosynthetic_genes.py
"""
import csv
import glob
import gzip
import os

STORE = "/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/BFD_function/results/function/antismash"
ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
OUT = os.path.join(ROOT, "results", "store_terpene_biosynthetic_genes.tsv.gz")


def rows(path):
    with gzip.open(path, "rt") as fh:
        header = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            yield dict(zip(header, line.rstrip("\n").split("\t")))


def main():
    n = 0
    with gzip.open(OUT, "wt", newline="") as out:
        w = csv.writer(out, delimiter="\t")
        w.writerow(["gene_id", "genome", "record", "region", "gene_kind", "functions"])
        for rpath in sorted(glob.glob(os.path.join(STORE, "*", "*.antismash.regions.tsv.gz"))):
            cpath = rpath.replace(".regions.tsv.gz", ".cds.tsv.gz")
            if not os.path.exists(cpath):
                continue
            genome = os.path.basename(rpath).split(".")[0]
            terp = set()
            for r in rows(rpath):
                if "terpene" in r["products"].split(";"):
                    terp.add((r["record"], r["region"]))
            if not terp:
                continue
            seen = set()
            for c in rows(cpath):
                if (c["record"], c["region"]) not in terp:
                    continue
                if not (c["gene_kind"] or "").startswith("biosynthetic"):
                    continue
                key = (c["locus_tag"], c["region"])
                if key in seen:
                    continue
                seen.add(key)
                n += 1
                w.writerow([c["locus_tag"], genome, c["record"], c["region"], c["gene_kind"], c["functions"]])
    print("rows", n)


if __name__ == "__main__":
    main()
