#!/usr/bin/env python3
"""UbiA genes in terpene or hybrid regions, using antiSMASH store membership (EBC 077 section 4, rechecked).

Same logic as scripts/ubia_terpene_region_whitelist.py (v5 snapshot), with region membership from
results/antismash_store_genes.tsv.gz and the UbiA gene list from results/ebc068_gene_calls_store.tsv.gz.
Whitelist species from refs/ebc077/census_features_wl_all.csv.gz (unchanged).
Outputs: results/ubia_terpene_region_store_{species,genes,summary}.tsv / .txt
Run: python3 scripts/ubia_terpene_region_store.py
"""
import os

import duckdb

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
CENSUS = os.path.join(ROOT, "refs", "ebc077", "census_features_wl_all.csv.gz")
GENES = os.path.join(ROOT, "results", "ebc068_gene_calls_store.tsv.gz")
MEMB = os.path.join(ROOT, "results", "antismash_store_genes.tsv.gz")
RES = os.path.join(ROOT, "results")

con = duckdb.connect()
con.sql(f"""
CREATE TABLE wl AS
SELECT species, bool_or(wl_terp) AS w_any,
  bool_or(wl_terp AND best AND cos >= 0.85 AND mp <= 30) AS w_hq,
  count(DISTINCT skeleton) FILTER (WHERE wl_terp) AS n_struct_any,
  count(DISTINCT skeleton) FILTER (WHERE wl_terp AND best AND cos >= 0.85 AND mp <= 30) AS n_struct_hq
FROM read_csv('{CENSUS}', header=true, auto_detect=true) WHERE species IS NOT NULL GROUP BY species
""")
con.sql(f"""
CREATE TABLE ubia AS
SELECT gene_id, genome, species, phylum FROM read_csv('{GENES}', delim='\\t', header=true, all_varchar=true)
WHERE list_contains(string_split(groups,';'),'UbiA_PT') AND species IS NOT NULL
""")
con.sql(f"""
CREATE TABLE gene_region AS
SELECT gene_id, products, (products = 'terpene') AS pure_terp,
       list_contains(string_split(products,';'),'terpene') AS has_terp
FROM read_csv('{MEMB}', delim='\\t', header=true, all_varchar=true)
WHERE gene_id IN (SELECT gene_id FROM ubia)
""")
con.sql("""
CREATE TABLE ubia_class AS
SELECT u.gene_id, u.genome, u.species, u.phylum,
  coalesce(bool_or(gr.pure_terp), false) AS in_pure_terpene,
  coalesce(bool_or(gr.has_terp AND NOT gr.pure_terp), false) AS in_hybrid_terpene,
  string_agg(DISTINCT gr.products, ' | ') FILTER (WHERE gr.has_terp) AS terp_region_products
FROM ubia u LEFT JOIN gene_region gr USING (gene_id)
GROUP BY u.gene_id, u.genome, u.species, u.phylum
""")
con.sql(f"""
COPY (SELECT u.species, coalesce(w.w_any,false) AS w_any_species, coalesce(w.n_struct_any,0) AS n_struct_any,
  coalesce(w.w_hq,false) AS w_hq_species, coalesce(w.n_struct_hq,0) AS n_struct_hq, count(*) AS ubia_genes,
  count(*) FILTER (WHERE in_pure_terpene) AS ubia_in_pure_terpene,
  count(*) FILTER (WHERE in_hybrid_terpene) AS ubia_in_hybrid_terpene,
  count(*) FILTER (WHERE in_pure_terpene OR in_hybrid_terpene) AS ubia_in_terpene_or_hybrid
  FROM ubia_class u LEFT JOIN wl w USING (species) GROUP BY ALL ORDER BY ubia_in_terpene_or_hybrid DESC, species)
TO '{RES}/ubia_terpene_region_store_species.tsv' (DELIMITER '\\t', HEADER)
""")
con.sql(f"""
COPY (SELECT uc.gene_id, uc.genome, uc.species, uc.phylum, coalesce(w.w_any,false) AS w_any_species,
  coalesce(w.w_hq,false) AS w_hq_species, uc.in_pure_terpene, uc.in_hybrid_terpene, uc.terp_region_products
  FROM ubia_class uc LEFT JOIN wl w USING (species) WHERE uc.in_pure_terpene OR uc.in_hybrid_terpene
  ORDER BY w_any_species DESC, species, gene_id)
TO '{RES}/ubia_terpene_region_store_genes.tsv' (DELIMITER '\\t', HEADER)
""")
r = con.sql("""
SELECT count(*), count(*) FILTER (WHERE in_pure_terpene OR in_hybrid_terpene),
  count(*) FILTER (WHERE in_pure_terpene), count(*) FILTER (WHERE in_hybrid_terpene)
FROM ubia_class""").fetchone()
s = con.sql("""
SELECT count(DISTINCT species) FILTER (WHERE w_any AND in_t), count(*) FILTER (WHERE w_any AND in_t),
  count(DISTINCT species) FILTER (WHERE w_hq AND in_t), count(*) FILTER (WHERE w_hq AND in_t)
FROM (SELECT u.*, (u.in_pure_terpene OR u.in_hybrid_terpene) AS in_t, coalesce(w.w_any,false) AS w_any,
  coalesce(w.w_hq,false) AS w_hq FROM ubia_class u LEFT JOIN wl w USING (species))""").fetchone()
with open(os.path.join(RES, "ubia_terpene_region_store_summary.txt"), "w") as fh:
    fh.write(f"UbiA genes (store gene table): {r[0]}\n")
    fh.write(f"UbiA genes in terpene or hybrid region: {r[1]} (pure terpene {r[2]}; hybrid {r[3]})\n")
    fh.write(f"species with W_any structure and a UbiA gene in terpene or hybrid region: {s[0]} (genes {s[1]})\n")
    fh.write(f"species with W_hq structure and a UbiA gene in terpene or hybrid region: {s[2]} (genes {s[3]})\n")
print(open(os.path.join(RES, "ubia_terpene_region_store_summary.txt")).read())
