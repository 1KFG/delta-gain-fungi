#!/usr/bin/env python3
"""Collect antiSMASH region and gene membership from the BFD antiSMASH store (antiSMASH 8.0.4, lite).

Store: Fungi_BFD_runs/BFD_function/results/function/antismash/<bucket>/<genome>.antismash.{regions,cds}.tsv.gz
(runs written 2026-11-24 to 2026-12-02). The v5 snapshot (EBC_share/antismash_v5_20261127, built 2026-11-27)
lacks runs written after its build date, so it is superseded for region calls.

Outputs (results/, gitignored):
  antismash_store_regions.tsv.gz : one row per region (genome, record, region, products, n_cds)
  antismash_store_genes.tsv.gz   : one row per gene inside a region (gene_id, genome, record, region, products)
  antismash_store_summary.txt    : counts; genomes with a run; genomes with regions
Run: python3 scripts/antismash_store_membership.py
"""
import glob
import gzip
import os

STORE = "/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/BFD_function/results/function/antismash"
ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
RES = os.path.join(ROOT, "results")


def rows(path):
    with gzip.open(path, "rt") as fh:
        header = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            yield dict(zip(header, line.rstrip("\n").split("\t")))


def main():
    regs = gzip.open(os.path.join(RES, "antismash_store_regions.tsv.gz"), "wt")
    genes = gzip.open(os.path.join(RES, "antismash_store_genes.tsv.gz"), "wt")
    regs.write("genome\trecord\tregion\tproducts\tn_cds\tcontig_edge\n")
    genes.write("gene_id\tgenome\trecord\tregion\tproducts\n")
    n_run = n_reg = n_region = n_gene = 0
    for rpath in sorted(glob.glob(os.path.join(STORE, "*", "*.antismash.regions.tsv.gz"))):
        genome = os.path.basename(rpath).split(".")[0]
        n_run += 1
        region_products = {}
        for r in rows(rpath):
            region_products[(r["record"], r["region"])] = r["products"]
            n_region += 1
            regs.write(f"{genome}\t{r['record']}\t{r['region']}\t{r['products']}\t{r['n_cds']}\t{r['contig_edge']}\n")
        if not region_products:
            continue
        n_reg += 1
        cpath = rpath.replace(".regions.tsv.gz", ".cds.tsv.gz")
        if not os.path.exists(cpath):
            continue
        seen = set()
        for c in rows(cpath):
            key = (c["record"], c["region"])
            if key not in region_products:
                continue
            gid = c["locus_tag"]
            if (gid, key) in seen:
                continue
            seen.add((gid, key))
            n_gene += 1
            genes.write(f"{gid}\t{genome}\t{c['record']}\t{c['region']}\t{region_products[key]}\n")
    regs.close()
    genes.close()
    with open(os.path.join(RES, "antismash_store_summary.txt"), "w") as fh:
        fh.write(f"genomes with an antiSMASH store run: {n_run}\n")
        fh.write(f"genomes with at least one region: {n_reg}\n")
        fh.write(f"regions: {n_region}\n")
        fh.write(f"gene-region memberships: {n_gene}\n")
    print(open(os.path.join(RES, "antismash_store_summary.txt")).read())


if __name__ == "__main__":
    main()
