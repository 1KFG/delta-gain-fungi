#!/usr/bin/env python3
"""Species-level summary of the EBC 068 / 034 gene calls on antiSMASH store membership.

Same columns and formula as the species summary in ebc068_terpene_calls.sql (the 034 reply), built from
results/ebc068_gene_calls_store.tsv.gz (scripts/ebc068_gene_calls_store.py). genomes_v5 is the count of
genomes per species in results/genome_table.tsv (unchanged normaliser).
Outputs:
  results/ebc068_species_summary_store.tsv.gz
  results/ebc068_species_summary_store_compare.txt : totals and species count against the v5 summary (34 reply)
Run: python3 scripts/ebc068_species_summary_store.py
"""
import glob
import os

import duckdb

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
RES = os.path.join(ROOT, "results")
GENES = os.path.join(RES, "ebc068_gene_calls_store.tsv.gz")
GT = os.path.join(RES, "genome_table.tsv")
V5_SUM = glob.glob(os.path.expanduser(
    "/scratch/jstajich/32674391/claude-1181/-bigdata-stajichlab-shared-projects-BFD-DeltaGain-Fungi/*/scratchpad/EBC-KT/collab/to-ebc/2026-12-03-bfd-hpcc-master-034-reply-to-068-terpene-calls.species_summary.tsv.gz"))
OUT = os.path.join(RES, "ebc068_species_summary_store.tsv.gz")

con = duckdb.connect()
con.sql(f"""
COPY (
 WITH gen AS (SELECT species, count(*) AS genomes_v5 FROM read_csv('{GT}', delim='\\t', header=true, all_varchar=true) GROUP BY 1),
 g AS (SELECT * FROM read_csv('{GENES}', delim='\\t', header=true, all_varchar=true)),
 per AS (SELECT species,
   count(*) AS genes_any_family,
   count(*) FILTER (WHERE region_cat='in_terpene_region') AS genes_in_terpene_region,
   count(*) FILTER (WHERE sterol_flag='true') AS genes_sterol_flagged,
   count(*) FILTER (WHERE region_cat='in_terpene_region' AND sterol_flag<>'true') AS genes_terp_region_nonsterol,
   count(DISTINCT genome) AS genomes_with_any_family,
   count(*) FILTER (WHERE list_contains(string_split(groups,';'),'tps_class_I')) AS genes_tps_class_I,
   count(*) FILTER (WHERE list_contains(string_split(groups,';'),'class_II_cyclase')) AS genes_class_II_cyclase,
   count(*) FILTER (WHERE list_contains(string_split(groups,';'),'polyprenyl_synth')) AS genes_polyprenyl_synth,
   count(*) FILTER (WHERE list_contains(string_split(groups,';'),'UbiA_PT')) AS genes_UbiA_PT,
   count(*) FILTER (WHERE list_contains(string_split(groups,';'),'SQS_PSY')) AS genes_SQS_PSY,
   count(*) FILTER (WHERE list_contains(string_split(groups,';'),'SE_sterol')) AS genes_SE_sterol
  FROM g WHERE species IS NOT NULL AND species <> '' GROUP BY 1)
 SELECT per.*, gen.genomes_v5 FROM per LEFT JOIN gen USING (species) ORDER BY species
) TO '{OUT}' (DELIMITER '\\t', HEADER, COMPRESSION gzip)
""")
lines = []
new = con.sql(f"SELECT count(*), sum(genes_any_family), sum(genes_in_terpene_region), sum(genes_tps_class_I), sum(genes_UbiA_PT) FROM read_csv('{OUT}', delim='\\t', header=true, all_varchar=false)").fetchone()
lines.append(f"store: species {new[0]}, genes_any_family {new[1]}, genes_in_terpene_region {new[2]}, tps_class_I {new[3]}, UbiA_PT {new[4]}")
if V5_SUM:
    old = con.sql(f"SELECT count(*), sum(genes_any_family), sum(genes_in_terpene_region), sum(genes_tps_class_I), sum(genes_UbiA_PT) FROM read_csv('{V5_SUM[0]}', delim='\\t', header=true, all_varchar=false)").fetchone()
    lines.append(f"v5 (34 reply): species {old[0]}, genes_any_family {old[1]}, genes_in_terpene_region {old[2]}, tps_class_I {old[3]}, UbiA_PT {old[4]}")
else:
    lines.append("v5 (34 reply) summary file not found in the EBC-KT scratch clone")
with open(os.path.join(RES, "ebc068_species_summary_store_compare.txt"), "w") as fh:
    fh.write("\n".join(lines) + "\n")
print("\n".join(lines))
