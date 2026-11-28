#!/usr/bin/env python3
"""Run region_summaries.sql on the v5 snapshot. Usage: region_summaries.py V5_DIR OUTDIR
Writes one CSV per '-- name:' block of the SQL file."""
import sys, os, re, csv, duckdb
v5, out = sys.argv[1], sys.argv[2]
os.makedirs(out, exist_ok=True)
here = os.path.dirname(os.path.abspath(__file__))
c = duckdb.connect()
c.execute("PRAGMA threads=8")
tsv = lambda f: f"read_csv('{v5}/{f}',delim='\t',header=true,sample_size=-1)"
c.execute(f"""CREATE TABLE R AS SELECT r.*, g.phylum, g."class" AS class, g."order" AS "order", g.family, g.genus
              FROM {tsv('regions_v5.tsv.gz')} r JOIN {tsv('genomes_v5.tsv.gz')} g ON g.genome = r.genome""")
c.execute(f"""CREATE TABLE G AS
  SELECT locustag AS genome, record, region, array_to_string(list_sort(list_distinct(list(tok))), ',') AS sig FROM (
    SELECT locustag, record, region,
           unnest(CASE WHEN len(regexp_extract_all(functions, 'SMCOG[0-9]+')) = 0 THEN ['none'] ELSE regexp_extract_all(functions, 'SMCOG[0-9]+') END) AS tok
    FROM '{v5}/bgc_cluster_gene.parquet' WHERE gene_kind = 'biosynthetic') GROUP BY 1,2,3""")
sql = open(f"{here}/region_summaries.sql").read()
for block in re.split(r"\n-- name: ", "\n" + sql)[1:]:
    name, _, body = block.partition("\n")
    q = "\n".join(l for l in body.splitlines() if not l.strip().startswith("--")).strip().rstrip(";")
    cur = c.execute(q); cols = [d[0] for d in cur.description]; rows = cur.fetchall()
    with open(f"{out}/{name.strip()}.csv", "w", newline="") as fh:
        w = csv.writer(fh); w.writerow(cols); w.writerows(rows)
    print(name.strip(), len(rows), "rows", flush=True)
