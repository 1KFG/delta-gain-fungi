#!/usr/bin/env python3
"""Rebuild the EBC 068 / 034 gene table using antiSMASH 8.0.4 store membership.

Same families, groups, sterol flags and E-value filter (< 1e-5) as scripts/ebc068_terpene_calls.sql.
Region category uses the store (results/antismash_store_genes.tsv.gz): in_terpene_region if any store
region of the gene has the exact token 'terpene'; in_other_region if it lies in another store region;
in_no_region otherwise. The v5 table (EBC_share/bfd_hpcc_068, 2026-12-03) used the v5 snapshot.
Outputs:
  results/ebc068_gene_calls_store.tsv.gz : gene level, same columns as the v5 table
  results/ebc068_gene_calls_store_compare.txt : region category counts, v5 vs store
Run: python3 scripts/ebc068_gene_calls_store.py
"""
import os

import duckdb

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
RES = os.path.join(ROOT, "results")
PFAM = "/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/tables/pfam.parquet"
GENES = os.path.join(RES, "antismash_store_genes.tsv.gz")
V5_TABLE = "/bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi/EBC_share/bfd_hpcc_068/ebc068_gene_calls.tsv.gz"
FAM = [("Terpene_syn_C_2", "tps_class_I", 0), ("Terpene_synth_C", "tps_class_I", 0), ("Terpene_synth", "tps_class_I", 0),
       ("SQHop_cyclase_N", "class_II_cyclase", 1), ("SQHop_cyclase_C", "class_II_cyclase", 1),
       ("polyprenyl_synt", "polyprenyl_synth", 0), ("UbiA", "UbiA_PT", 0),
       ("SQS_PSY", "SQS_PSY", 1), ("SE", "SE_sterol", 1)]
con = duckdb.connect()
con.sql("SET memory_limit='8GB'")
con.sql("CREATE TABLE fam AS SELECT * FROM (VALUES " + ",".join(f"('{a}','{b}',{c})" for a, b, c in FAM) + ") t(pfam_id, grp, sterol)")
con.sql(f"""
CREATE TABLE hits AS
SELECT replace(p.protein_id,'-T1','') AS gene_id, p.pfam_id, f.grp, f.sterol, p.domain_i_evalue
FROM read_parquet('{PFAM}') p JOIN fam f USING (pfam_id)
WHERE p.protein_id LIKE '%-T1' AND p.domain_i_evalue < 1e-5
""")
con.sql(f"""
CREATE TABLE sg AS SELECT gene_id, bool_or(list_contains(string_split(products,';'),'terpene')) AS in_terp
FROM read_csv('{GENES}', delim='\\t', header=true, all_varchar=true) GROUP BY gene_id
""")
con.sql("""
CREATE TABLE gene_cat AS
SELECT h.gene_id,
  CASE WHEN s.in_terp THEN 'in_terpene_region' WHEN s.gene_id IS NOT NULL THEN 'in_other_region' ELSE 'in_no_region' END AS region_cat
FROM (SELECT DISTINCT gene_id FROM hits) h LEFT JOIN sg s USING (gene_id)
""")
con.sql(f"""
COPY (
  SELECT h.gene_id, split_part(h.gene_id,'_',1) AS genome, gt.species, gt.phylum,
    string_agg(DISTINCT h.pfam_id, ';' ORDER BY h.pfam_id) AS pfams,
    string_agg(DISTINCT h.grp, ';' ORDER BY h.grp) AS groups,
    bool_or(h.sterol = 1) AS sterol_flag, gc.region_cat
  FROM hits h JOIN gene_cat gc USING (gene_id)
  LEFT JOIN (SELECT DISTINCT genome, species, phylum FROM read_csv('{V5_TABLE}', delim='\t', header=true, all_varchar=true)) gt ON gt.genome = split_part(h.gene_id,'_',1)
  GROUP BY ALL ORDER BY genome, gene_id
) TO '{RES}/ebc068_gene_calls_store.tsv.gz' (DELIMITER '\\t', HEADER, COMPRESSION gzip);
""")
v5 = con.sql(f"SELECT region_cat, count(*) FROM read_csv('{V5_TABLE}', delim='\\t', header=true, all_varchar=true) GROUP BY 1 ORDER BY 1").fetchall()
st = con.sql(f"SELECT region_cat, count(*) FROM read_csv('{RES}/ebc068_gene_calls_store.tsv.gz', delim='\\t', header=true, all_varchar=true) GROUP BY 1 ORDER BY 1").fetchall()
with open(os.path.join(RES, "ebc068_gene_calls_store_compare.txt"), "w") as fh:
    fh.write("rows (gene x group) by region category\nv5:\n")
    for r in v5: fh.write(f"  {r[0]}: {r[1]}\n")
    fh.write("store:\n")
    for r in st: fh.write(f"  {r[0]}: {r[1]}\n")
print(open(os.path.join(RES, "ebc068_gene_calls_store_compare.txt")).read())
