#!/usr/bin/env python3
"""EBC 077 section 4: UbiA genes in terpene or terpene-hybrid antiSMASH regions, for species with a
whitelisted fungal terpenoid.

Whitelist (EBC 077; census_whitelist_aggregate.py in EBC repo commit eb8f129, input copied to
refs/ebc077/census_features_wl_all.csv.gz):
  W_any: a feature whose skeleton is a MIBiG fungal terpene-class compound (wl_terp True; as in census_whitelist_aggregate.py).
  W_hq : W_any with best hit, cosine >= 0.85 and <= 30 matched peaks.
A species has a whitelisted structure if it has at least one W_any feature (or W_hq for the strict set).
The EBC census reports 231 species for W_any and 11 for W_hq; this script must reproduce those counts (checked in the run summary).

UbiA genes: gene rows with group UbiA_PT in EBC_share/bfd_hpcc_068/ebc068_gene_calls.tsv.gz (034 table).
Region: antiSMASH v5 regions that contain the gene (bgc_cluster_gene.gene_id, EBC_share/antismash_v5_20261127).
  pure_terpene   : region product list is exactly 'terpene'
  hybrid_terpene : 'terpene' is one product among others; partners are listed
The 034 rule (exact token 'terpene') treats both as in_terpene_region. This script splits them.
'terpene-precursor' is a different token and is not counted as terpene.

Outputs (results/):
  ubia_terpene_region_species.tsv : per species; whitelist flags; UbiA counts by region class
  ubia_terpene_region_genes.tsv   : per UbiA gene in a terpene or hybrid region (all species), whitelist flags
  ubia_terpene_region_summary.txt : totals
Run: PYTHONNOUSERSITE=1 python3 scripts/ubia_terpene_region_whitelist.py
"""
import os

import duckdb

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
CENSUS = os.path.join(ROOT, "refs", "ebc077", "census_features_wl_all.csv.gz")
GENES = "/bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi/EBC_share/bfd_hpcc_068/ebc068_gene_calls.tsv.gz"
AS = "/bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi/EBC_share/antismash_v5_20261127"
RES = os.path.join(ROOT, "results")

con = duckdb.connect()
con.sql(f"""
CREATE TABLE wl AS
SELECT species,
  bool_or(wl_terp) AS w_any,
  bool_or(wl_terp AND best AND cos >= 0.85 AND mp <= 30) AS w_hq,
  count(DISTINCT skeleton) FILTER (WHERE wl_terp) AS n_struct_any,
  count(DISTINCT skeleton) FILTER (WHERE wl_terp AND best AND cos >= 0.85 AND mp <= 30) AS n_struct_hq
FROM read_csv('{CENSUS}', header=true, auto_detect=true)
WHERE species IS NOT NULL
GROUP BY species
""")
con.sql(f"""
CREATE TABLE ubia AS
SELECT gene_id, genome, species, phylum
FROM read_csv('{GENES}', delim='\\t', header=true, all_varchar=true)
WHERE list_contains(string_split(groups,';'),'UbiA_PT') AND species IS NOT NULL
""")
# Each gene, each antiSMASH region that contains it, with the region product list
con.sql(f"""
CREATE TABLE gene_region AS
SELECT g.gene_id, g.locustag, g.record, g.region, c.products,
  (c.products = 'terpene') AS pure_terp,
  list_contains(string_split(c.products,';'),'terpene') AS has_terp
FROM read_parquet('{AS}/bgc_cluster_gene.parquet') g
JOIN read_parquet('{AS}/bgc_cluster.parquet') c USING (locustag, record, region)
WHERE g.gene_id IN (SELECT gene_id FROM ubia)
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
COPY (
  SELECT u.species,
    coalesce(w.w_any, false) AS w_any_species, coalesce(w.n_struct_any, 0) AS n_struct_any,
    coalesce(w.w_hq, false) AS w_hq_species, coalesce(w.n_struct_hq, 0) AS n_struct_hq,
    count(*) AS ubia_genes,
    count(*) FILTER (WHERE in_pure_terpene) AS ubia_in_pure_terpene,
    count(*) FILTER (WHERE in_hybrid_terpene) AS ubia_in_hybrid_terpene,
    count(*) FILTER (WHERE in_pure_terpene OR in_hybrid_terpene) AS ubia_in_terpene_or_hybrid
  FROM ubia_class u LEFT JOIN wl w USING (species)
  GROUP BY ALL ORDER BY ubia_in_terpene_or_hybrid DESC, species
) TO '{RES}/ubia_terpene_region_species.tsv' (DELIMITER '\\t', HEADER);
""")
con.sql(f"""
COPY (
  SELECT uc.gene_id, uc.genome, uc.species, uc.phylum,
    coalesce(w.w_any, false) AS w_any_species, coalesce(w.w_hq, false) AS w_hq_species,
    uc.in_pure_terpene, uc.in_hybrid_terpene, uc.terp_region_products
  FROM ubia_class uc LEFT JOIN wl w USING (species)
  WHERE uc.in_pure_terpene OR uc.in_hybrid_terpene
  ORDER BY w_any_species DESC, species, gene_id
) TO '{RES}/ubia_terpene_region_genes.tsv' (DELIMITER '\\t', HEADER);
""")
summ = con.sql("""
SELECT
  count(*) AS ubia_genes_total,
  count(*) FILTER (WHERE in_pure_terpene OR in_hybrid_terpene) AS ubia_in_terp_or_hybrid,
  count(*) FILTER (WHERE in_pure_terpene) AS ubia_in_pure,
  count(*) FILTER (WHERE in_hybrid_terpene) AS ubia_in_hybrid
FROM ubia_class""").fetchall()[0]
sp = con.sql("""
SELECT
  count(DISTINCT species) AS species_with_ubia,
  count(DISTINCT species) FILTER (WHERE w_any) AS species_w_any_with_ubia,
  count(DISTINCT species) FILTER (WHERE w_any AND in_t) AS species_w_any_ubia_in_terp_or_hybrid,
  count(DISTINCT species) FILTER (WHERE w_hq AND in_t) AS species_w_hq_ubia_in_terp_or_hybrid,
  count(*) FILTER (WHERE w_any AND in_t) AS genes_w_any_in_terp_or_hybrid,
  count(*) FILTER (WHERE w_hq AND in_t) AS genes_w_hq_in_terp_or_hybrid
FROM (SELECT u.*, (u.in_pure_terpene OR u.in_hybrid_terpene) AS in_t,
             coalesce(w.w_any,false) AS w_any, coalesce(w.w_hq,false) AS w_hq
      FROM ubia_class u LEFT JOIN wl w USING (species))
""").fetchall()[0]
with open(os.path.join(RES, "ubia_terpene_region_summary.txt"), "w") as fh:
    fh.write(f"UbiA genes (034 table): {summ[0]}\n")
    fh.write(f"UbiA genes in terpene or hybrid region: {summ[1]} (pure terpene {summ[2]}; hybrid {summ[3]})\n")
    fh.write(f"species with UbiA genes: {sp[0]}\n")
    fh.write(f"species with W_any structure and UbiA gene: {sp[1]}\n")
    fh.write(f"species with W_any structure and a UbiA gene in terpene or hybrid region: {sp[2]} (genes {sp[4]})\n")
    fh.write(f"species with W_hq structure and a UbiA gene in terpene or hybrid region: {sp[3]} (genes {sp[5]})\n")
print(open(os.path.join(RES, "ubia_terpene_region_summary.txt")).read())
