#!/usr/bin/env python3
"""Rebuild the TPS candidate set outside terpene regions, using antiSMASH 8.0.4 store membership.

Replaces the v5 snapshot region calls in scripts/pfam_vs_antismash_terpene.sql (the snapshot was built
2026-11-27 and lacks later store runs, e.g. FE07DE89 and F1A56572, run 2026-12-02).
Same Pfam list, E-value filter (< 1e-5) and terpene-region rule (exact token 'terpene') as the v5 SQL.
Inputs:
  Fungi_BFD_runs/tables/pfam.parquet
  results/antismash_store_genes.tsv.gz   (scripts/antismash_store_membership.py)
  results/antismash_store_regions.tsv.gz
  results/tps_candidates_outside_terpene_regions.tsv (v5 categories, for comparison)
Outputs:
  results/tps_candidates_store.tsv     : TPS-specific Pfam genes outside terpene regions (store categories)
  results/tps_candidates_store_compare.tsv : gene-level change between v5 and store categories
  results/tps_candidates_store_summary.txt
Run: python3 scripts/tps_candidates_store.py
"""
import os

import duckdb

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
RES = os.path.join(ROOT, "results")
PFAM = "/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/tables/pfam.parquet"
GENES = os.path.join(RES, "antismash_store_genes.tsv.gz")
REGS = os.path.join(RES, "antismash_store_regions.tsv.gz")
V5 = os.path.join(RES, "tps_candidates_outside_terpene_regions.tsv")
TP_IDS = ["Terpene_syn_C_2", "Terpene_synth", "Terpene_synth_C", "polyprenyl_synt", "SQHop_cyclase_C",
          "SQHop_cyclase_N", "Prenyltrans", "Trp_DMAT", "Lycopene_cycl", "phytoene_synt", "UbiA", "DMAT"]
TPS_SPECIFIC = ["Terpene_syn_C_2", "Terpene_synth", "Terpene_synth_C", "SQHop_cyclase_C", "SQHop_cyclase_N"]

con = duckdb.connect()
con.sql(f"""
CREATE TABLE hits AS
SELECT replace(p.protein_id,'-T1','') AS gene_id, p.pfam_id, p.domain_i_evalue
FROM read_parquet('{PFAM}') p
WHERE p.protein_id LIKE '%-T1' AND p.domain_i_evalue < 1e-5
  AND p.pfam_id IN ({",".join("'" + x + "'" for x in TP_IDS)})
""")
con.sql(f"""
CREATE TABLE store_gene AS
SELECT gene_id, bool_or(list_contains(string_split(products,';'),'terpene')) AS in_terp,
       count(*) AS n_regions_gene
FROM read_csv('{GENES}', delim='\\t', header=true, all_varchar=true)
GROUP BY gene_id
""")
con.sql(f"""
CREATE TABLE store_genome AS
SELECT genome, count(*) AS n_regions_store FROM read_csv('{REGS}', delim='\\t', header=true, all_varchar=true)
GROUP BY genome
""")
con.sql("""
CREATE TABLE gene_cat AS
SELECT h.gene_id, h.pfam_id, h.domain_i_evalue,
  CASE WHEN s.in_terp THEN 'in_terpene_region'
       WHEN s.gene_id IS NOT NULL THEN 'in_other_region' ELSE 'in_no_region' END AS cat_store,
  substr(h.gene_id,1,8) AS genome
FROM hits h LEFT JOIN store_gene s USING (gene_id)
""")
con.sql(f"""
CREATE TABLE v5 AS SELECT gene_id, cat AS cat_v5, n_regions_v5 FROM read_csv('{V5}', delim='\\t', header=true, all_varchar=true)
""")
con.sql(f"""
COPY (
  SELECT g.gene_id, g.genome, g.pfam_id, g.domain_i_evalue, g.cat_store,
         coalesce(v.cat_v5, 'not_in_v5_candidates') AS cat_v5,
         coalesce(sg.n_regions_store, 0) AS n_regions_store
  FROM gene_cat g LEFT JOIN v5 v USING (gene_id) LEFT JOIN store_genome sg ON sg.genome = g.genome
  WHERE g.pfam_id IN ({",".join("'" + x + "'" for x in TPS_SPECIFIC)}) AND g.cat_store <> 'in_terpene_region'
  ORDER BY g.genome, g.gene_id
) TO '{RES}/tps_candidates_store.tsv' (DELIMITER '\\t', HEADER);
""")
con.sql(f"""
COPY (
  SELECT coalesce(g.gene_id, v.gene_id) AS gene_id, v.cat_v5, g.cat_store, g.pfam_id
  FROM (SELECT gene_id, pfam_id, cat_store FROM gene_cat WHERE pfam_id IN ({",".join("'" + x + "'" for x in TPS_SPECIFIC)})) g
  FULL OUTER JOIN v5 v USING (gene_id)
  WHERE coalesce(v.cat_v5,'') <> coalesce(g.cat_store,'') OR v.gene_id IS NULL OR g.gene_id IS NULL
  ORDER BY 1
) TO '{RES}/tps_candidates_store_compare.tsv' (DELIMITER '\\t', HEADER);
""")
out = os.path.join(RES, "tps_candidates_store_summary.txt")
with open(out, "w") as fh:
    fh.write("TPS-specific Pfam genes (E < 1e-5), store categories:\n")
    for r in con.sql(f"""SELECT cat_store, count(DISTINCT gene_id) FROM gene_cat WHERE pfam_id IN ({",".join("'" + x + "'" for x in TPS_SPECIFIC)}) GROUP BY 1 ORDER BY 1""").fetchall():
        fh.write(f"  {r[0]}: {r[1]}\n")
    fh.write("Outside terpene regions (store): genes and genomes\n")
    r = con.sql(f"""SELECT count(DISTINCT gene_id), count(DISTINCT genome) FROM gene_cat WHERE pfam_id IN ({",".join("'" + x + "'" for x in TPS_SPECIFIC)}) AND cat_store <> 'in_terpene_region'""").fetchone()
    fh.write(f"  genes {r[0]}, genomes {r[1]}\n")
    fh.write("v5 candidates for comparison: see results/tps_candidates_outside_terpene_regions.tsv\n")
    fh.write("Changed category (store vs v5), counts by pair:\n")
    for r in con.sql(f"""SELECT coalesce(cat_v5,'NA'), cat_store, count(*) FROM (SELECT g.gene_id, g.cat_store, v.cat_v5 FROM gene_cat g LEFT JOIN v5 v USING (gene_id) WHERE g.pfam_id IN ({",".join("'" + x + "'" for x in TPS_SPECIFIC)})) GROUP BY 1,2 ORDER BY 3 DESC""").fetchall():
        fh.write(f"  v5={r[0]} store={r[1]}: {r[2]}\n")
print(open(out).read())
