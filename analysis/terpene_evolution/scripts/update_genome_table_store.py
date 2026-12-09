#!/usr/bin/env python3
"""Update the n_terp_regions column of results/genome_table.tsv from the antiSMASH store.

build_genome_table.sql counted terpene regions from the v5 snapshot. This script replaces only that
column, counting regions whose product list has the exact token 'terpene' in the store
(results/antismash_store_regions.tsv.gz). All other columns are kept as they were.
The previous table is kept as results/genome_table_pre_store_2026-12-08.tsv.
No model script reads n_terp_regions (checked 2026-12-08); the kingdom model reads n_tps_pfam_genes.
Run: python3 scripts/update_genome_table_store.py
"""
import os

import duckdb

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
RES = os.path.join(ROOT, "results")
GT = os.path.join(RES, "genome_table.tsv")
REGS = os.path.join(RES, "antismash_store_regions.tsv.gz")
OUT = os.path.join(RES, "genome_table_store.tsv")

con = duckdb.connect()
con.sql(f"""
CREATE TABLE tr AS SELECT genome, count(*) AS n_store FROM read_csv('{REGS}', delim='\\t', header=true, all_varchar=true)
WHERE list_contains(string_split(products,';'),'terpene') GROUP BY 1
""")
gt_cols = [r[0] for r in con.sql(f"DESCRIBE SELECT * FROM read_csv('{GT}', delim='\\t', header=true, all_varchar=true)").fetchall()]
select = ", ".join(f'g."{c}"' if c != "n_terp_regions" else "coalesce(tr.n_store,0) AS n_terp_regions" for c in gt_cols)
con.sql(f"""
COPY (SELECT {select} FROM read_csv('{GT}', delim='\\t', header=true, all_varchar=true) g LEFT JOIN tr ON tr.genome = g.genome)
TO '{OUT}' (DELIMITER '\\t', HEADER)
""")
old = con.sql(f"SELECT sum(CAST(n_terp_regions AS INT)) FROM read_csv('{GT}', delim='\\t', header=true, all_varchar=true)").fetchone()[0]
new = con.sql(f"SELECT sum(CAST(n_terp_regions AS INT)), count(*) FILTER (WHERE CAST(n_terp_regions AS INT) <> 0) FROM read_csv('{OUT}', delim='\\t', header=true, all_varchar=true)").fetchone()
print(f"n_terp_regions total: v5 {old}; store {new[0]}; genomes with >=1 region in store {new[1]}")
