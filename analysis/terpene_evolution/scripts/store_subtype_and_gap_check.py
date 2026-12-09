#!/usr/bin/env python3
"""Subtype labels and Pfam gap classes for biosynthetic genes in terpene regions, on antiSMASH store membership.

Same logic as scripts/subtype_counts_exact.sql and scripts/pfam_gap_check.sql, with the store biosynthetic
gene table (scripts/store_terpene_biosynthetic_genes.py) in place of the v5 snapshot.
Outputs:
  results/store_subtype_counts.tsv
  results/store_gap_check.txt   (classes; the v5 values are in the saved outputs named in the file)
Run: python3 scripts/store_subtype_and_gap_check.py
"""
import os

import duckdb

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
RES = os.path.join(ROOT, "results")
BIO = os.path.join(RES, "store_terpene_biosynthetic_genes.tsv.gz")
GP = "/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/tables/gene_proteins.parquet"
PF = "/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/tables/pfam.parquet"

con = duckdb.connect()
con.sql("SET memory_limit='8GB'")
con.sql(f"CREATE TABLE bio AS SELECT DISTINCT gene_id, genome, gene_kind, functions FROM read_csv('{BIO}', delim='\\t', header=true, all_varchar=true)")
n_bio = con.sql("SELECT count(*) FROM bio").fetchone()[0]

# subtype labels, as in subtype_counts_exact.sql
sub = con.sql("""
SELECT regexp_extract(trim(f), ':\\s*(.*)$', 1) AS subtype, count(DISTINCT bio.gene_id) AS genes
FROM bio, unnest(string_split(bio.functions, '|')) AS t(f)
WHERE f LIKE 'biosynthetic (rule-based-clusters) terpene:%'
GROUP BY 1 ORDER BY genes DESC""").fetchall()
with open(os.path.join(RES, "store_subtype_counts.tsv"), "w") as fh:
    fh.write("subtype\tgenes\n")
    for r in sub:
        fh.write(f"{r[0]}\t{r[1]}\n")

# Pfam gap classes, as in pfam_gap_check.sql
con.sql(f"CREATE TABLE gp AS SELECT DISTINCT g.gene_id FROM read_parquet('{GP}') g JOIN bio ON g.gene_id = bio.gene_id")
con.sql(f"CREATE TABLE pf AS SELECT DISTINCT bio.gene_id FROM read_parquet('{PF}') p JOIN bio ON p.protein_id = bio.gene_id || '-T1'")
cls = con.sql("""
SELECT b.gene_id, b.genome, b.gene_kind,
  CASE WHEN pf.gene_id IS NOT NULL THEN 'pfam' WHEN gp.gene_id IS NOT NULL THEN 'protein_no_pfam' ELSE 'no_protein_row' END AS cls
FROM bio b LEFT JOIN pf USING (gene_id) LEFT JOIN gp USING (gene_id)""")
con.sql("CREATE TABLE cls AS SELECT * FROM cls")
tot = con.sql("SELECT count(*) FROM cls").fetchone()[0]
by = con.sql("SELECT cls, count(*) FROM cls GROUP BY 1 ORDER BY 2 DESC").fetchall()
gen_missing = con.sql("SELECT count(DISTINCT genome) FROM cls WHERE cls <> 'pfam'").fetchone()[0]
with open(os.path.join(RES, "store_gap_check.txt"), "w") as fh:
    fh.write(f"biosynthetic genes in store terpene regions: {tot} (rows distinct by gene_id; bio table rows {n_bio})\n")
    for r in by:
        fh.write(f"  {r[0]}: {r[1]} ({100.0 * r[1] / tot:.2f}%)\n")
    fh.write(f"genomes with a gene lacking a Pfam row: {gen_missing}\n")
    fh.write("v5 reference: results/pfam_gap_check_postremerge_2026-12-03.txt and results/subtype_counts_exact.txt\n")
print(open(os.path.join(RES, "store_gap_check.txt")).read())
print("subtype rows:", len(sub))
