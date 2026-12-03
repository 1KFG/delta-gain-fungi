-- EBC request 068: terpene synthase and prenyltransferase calls per gene and per species.
-- Pfam names are the ones present in BFD tables/pfam.parquet (checked 2026-12-03).
-- Filter: domain_i_evalue < 1e-5 (same threshold as the candidate set).
-- Families and groups:
--   tps_class_I      : Terpene_syn_C_2, Terpene_synth_C, Terpene_synth
--   class_II_cyclase : SQHop_cyclase_N, SQHop_cyclase_C (squalene-hopene and oxidosqualene cyclase domains)
--   polyprenyl_synth : polyprenyl_synt (GGPPS/FPPS)
--   UbiA_PT          : UbiA (UbiA-type prenyltransferase; meroterpenoids)
--   SQS_PSY          : SQS_PSY (squalene synthase / phytoene synthase; ambiguous, see caveat)
--   SE_sterol        : SE (squalene epoxidase; sterol primary metabolism)
-- Sterol flag: SQS_PSY, SE and the class II cyclase domains are primary metabolism in most fungi.
-- Region: antiSMASH v5 region of the gene, exact token 'terpene' (in_terpene_region), any other region (in_other_region),
-- or none (in_no_region). Uses the v5 snapshot in EBC_share.
-- Output: results/ebc068_gene_calls.tsv (gene level, large), results/ebc068_species_summary.tsv (species level).

SET memory_limit='8GB';
CREATE TEMP TABLE fam AS SELECT * FROM (VALUES
 ('Terpene_syn_C_2','tps_class_I',0),('Terpene_synth_C','tps_class_I',0),('Terpene_synth','tps_class_I',0),
 ('SQHop_cyclase_N','class_II_cyclase',1),('SQHop_cyclase_C','class_II_cyclase',1),
 ('polyprenyl_synt','polyprenyl_synth',0),('UbiA','UbiA_PT',0),
 ('SQS_PSY','SQS_PSY',1),('SE','SE_sterol',1)) t(pfam_id, grp, sterol);

CREATE TEMP TABLE hits AS
SELECT replace(p.protein_id,'-T1','') AS gene_id, p.pfam_id, f.grp, f.sterol, p.domain_i_evalue
FROM read_parquet('/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/tables/pfam.parquet') p
JOIN fam f USING (pfam_id)
WHERE p.protein_id LIKE '%-T1' AND p.domain_i_evalue < 1e-5;

CREATE TEMP TABLE gene_cat AS
SELECT h.gene_id,
  CASE WHEN bool_or(list_contains(string_split(c.products,';'),'terpene')) THEN 'in_terpene_region'
       WHEN count(c.locustag) > 0 THEN 'in_other_region' ELSE 'in_no_region' END AS region_cat
FROM (SELECT DISTINCT gene_id FROM hits) h
LEFT JOIN read_parquet('/bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi/EBC_share/antismash_v5_20261127/bgc_cluster_gene.parquet') g ON g.gene_id = h.gene_id
LEFT JOIN read_parquet('/bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi/EBC_share/antismash_v5_20261127/bgc_cluster.parquet') c
  ON c.locustag=g.locustag AND c.record=g.record AND c.region=g.region
GROUP BY h.gene_id;

CREATE TEMP TABLE genes AS
SELECT h.gene_id, split_part(h.gene_id,'_',1) AS genome, gt.species, gt.phylum,
  string_agg(DISTINCT h.pfam_id, ';' ORDER BY h.pfam_id) AS pfams,
  string_agg(DISTINCT h.grp, ';' ORDER BY h.grp) AS groups,
  bool_or(h.sterol = 1) AS sterol_flag,
  gc.region_cat
FROM hits h
JOIN gene_cat gc USING (gene_id)
LEFT JOIN read_csv('results/genome_table.tsv', delim='\t', header=true, all_varchar=true) gt
  ON gt.genome = split_part(h.gene_id,'_',1)
GROUP BY ALL;

COPY (SELECT * FROM genes ORDER BY genome, gene_id) TO 'results/ebc068_gene_calls.tsv' (DELIMITER '\t', HEADER);

-- species-level summary; genomes_in_bfd is the number of v5 genomes of that species (normalisation)
COPY (
 WITH gen AS (SELECT species, count(*) AS genomes_v5 FROM read_csv('results/genome_table.tsv', delim='\t', header=true, all_varchar=true) GROUP BY 1),
 per AS (SELECT species,
   count(*) AS genes_any_family,
   count(*) FILTER (WHERE region_cat='in_terpene_region') AS genes_in_terpene_region,
   count(*) FILTER (WHERE sterol_flag) AS genes_sterol_flagged,
   count(*) FILTER (WHERE region_cat='in_terpene_region' AND NOT sterol_flag) AS genes_terp_region_nonsterol,
   count(DISTINCT genome) AS genomes_with_any_family,
   count(*) FILTER (WHERE list_contains(string_split(groups,';'),'tps_class_I')) AS genes_tps_class_I,
   count(*) FILTER (WHERE list_contains(string_split(groups,';'),'class_II_cyclase')) AS genes_class_II_cyclase,
   count(*) FILTER (WHERE list_contains(string_split(groups,';'),'polyprenyl_synth')) AS genes_polyprenyl_synth,
   count(*) FILTER (WHERE list_contains(string_split(groups,';'),'UbiA_PT')) AS genes_UbiA_PT,
   count(*) FILTER (WHERE list_contains(string_split(groups,';'),'SQS_PSY')) AS genes_SQS_PSY,
   count(*) FILTER (WHERE list_contains(string_split(groups,';'),'SE_sterol')) AS genes_SE_sterol
  FROM genes WHERE species IS NOT NULL GROUP BY 1)
 SELECT per.*, gen.genomes_v5 FROM per LEFT JOIN gen USING (species) ORDER BY species
) TO 'results/ebc068_species_summary.tsv' (DELIMITER '\t', HEADER);
