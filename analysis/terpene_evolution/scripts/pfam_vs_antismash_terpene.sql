-- Terpene-type Pfam hits in BFD (protein_id = gene_id || '-T1') cross-referenced with v5 antiSMASH region membership.
-- Categories per gene: in_terpene_region | in_other_region | in_no_region.
-- Terpene region = product list contains the exact token 'terpene' (2026-12-02; v1 used LIKE '%terpene%', kept as results/pfam_vs_antismash_terpene.substring_LIKE_v1.txt).
-- The ID list is a PROPOSED set of Pfam names for terpene and prenyl-cyclase domains; not checked against Pfam accessions.
CREATE TABLE tp_ids AS SELECT * FROM (VALUES
 ('Terpene_syn_C_2'),('Terpene_synth'),('Terpene_synth_C'),('polyprenyl_synt'),('SQHop_cyclase_C'),
 ('SQHop_cyclase_N'),('Prenyltrans'),('Trp_DMAT'),('Lycopene_cycl'),('phytoene_synt'),('UbiA'),('DMAT')) t(pfam_id);
CREATE TABLE hits AS
SELECT p.protein_id, replace(p.protein_id, '-T1', '') AS gene_id, p.pfam_id, p.domain_i_evalue
FROM read_parquet('/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/tables/pfam.parquet') p JOIN tp_ids USING (pfam_id)
WHERE p.protein_id LIKE '%-T1';
CREATE TABLE gene_cat AS
SELECT h.gene_id, h.pfam_id, h.domain_i_evalue,
  CASE WHEN bool_or(list_contains(string_split(c.products, ';'), 'terpene')) THEN 'in_terpene_region'
       WHEN count(c.locustag) > 0 THEN 'in_other_region' ELSE 'in_no_region' END AS cat
FROM hits h
LEFT JOIN read_parquet('/bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi/EBC_share/antismash_v5_20261127/bgc_cluster_gene.parquet') g ON g.gene_id = h.gene_id
LEFT JOIN read_parquet('/bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi/EBC_share/antismash_v5_20261127/bgc_cluster.parquet') c ON c.locustag=g.locustag AND c.record=g.record AND c.region=g.region
WHERE h.domain_i_evalue < 1e-5
GROUP BY h.gene_id, h.pfam_id, h.domain_i_evalue;
SELECT 'genes_with_terpene_pfam_e1e-5' k, count(DISTINCT gene_id) n FROM gene_cat;
SELECT cat, count(DISTINCT gene_id) genes FROM (SELECT gene_id, cat FROM gene_cat) GROUP BY cat ORDER BY genes DESC;
SELECT pfam_id, cat, count(DISTINCT gene_id) genes FROM gene_cat GROUP BY 1,2 ORDER BY 1,3 DESC;
-- Terpene-specific families only (exclude generic prenyl/UbiA/prenyltransferase families), outside terpene regions.
CREATE TABLE tps_specific AS SELECT * FROM gene_cat WHERE pfam_id IN ('Terpene_syn_C_2','Terpene_synth','Terpene_synth_C','SQHop_cyclase_C','SQHop_cyclase_N') AND cat <> 'in_terpene_region';
SELECT 'tps_specific_outside_terpene_regions' k, count(DISTINCT gene_id) genes, count(DISTINCT substr(gene_id,1,8)) genomes FROM tps_specific;
SELECT cat, pfam_id, count(*) n FROM tps_specific GROUP BY 1,2 ORDER BY 1,3 DESC;
SELECT substr(t.gene_id,1,8) genome, count(*) n FROM tps_specific t GROUP BY 1 ORDER BY 2 DESC LIMIT 15;

-- Candidate list with genome status: does the genome have a v5 antiSMASH result, and how many regions does it have?
COPY (SELECT t.gene_id, substr(t.gene_id,1,8) AS genome, t.pfam_id, t.domain_i_evalue, t.cat,
             (SELECT count(*) FROM read_parquet('/bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi/EBC_share/antismash_v5_20261127/bgc_cluster.parquet') r WHERE split_part(r.locustag,'_',1) = substr(t.gene_id,1,8)) AS n_regions_v5
      FROM tps_specific t ORDER BY genome, gene_id)
  TO 'results/tps_candidates_outside_terpene_regions.tsv' (DELIMITER '\t', HEADER);
