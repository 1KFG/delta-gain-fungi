-- Genes in v5 terpene regions, joined to BFD per-protein Pfam (protein_id = gene_id || '-T1').
-- Region definition: the product list contains the exact token 'terpene' (products are ';'-separated).
-- This matches v5_terpene_counts.py. It excludes 'terpene-precursor' and similar products.
-- (v1 used products LIKE '%terpene%'; its output is kept as results/terpene_gene_pfam_join.substring_LIKE_v1.txt.)
-- Run: module load duckdb; duckdb < terpene_gene_pfam_join.sql
CREATE TABLE tr AS SELECT locustag, record, region FROM read_parquet('/bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi/EBC_share/antismash_v5_20261127/bgc_cluster.parquet') WHERE list_contains(string_split(products, ';'), 'terpene');
CREATE TABLE tg AS SELECT g.* FROM read_parquet('/bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi/EBC_share/antismash_v5_20261127/bgc_cluster_gene.parquet') g JOIN tr USING (locustag, record, region);
SELECT 'terpene_regions' AS k, count(*) AS n FROM tr;
SELECT 'terpene_region_gene_rows' AS k, count(*) AS n FROM tg;
SELECT gene_kind, count(*) AS n FROM tg GROUP BY 1 ORDER BY n DESC;
CREATE TABLE bio AS SELECT DISTINCT gene_id, gene_kind, gene_id || '-T1' AS pid FROM tg WHERE gene_kind LIKE 'biosynthetic%';
SELECT 'biosynthetic_genes' AS k, count(DISTINCT gene_id) AS n FROM bio;
CREATE TABLE bpf AS SELECT p.protein_id, p.pfam_id, p.full_seq_score FROM read_parquet('/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/tables/pfam.parquet') p JOIN bio ON p.protein_id = bio.pid;
CREATE TABLE bpf_ids AS SELECT DISTINCT replace(protein_id, '-T1', '') AS gene_id FROM bpf;
SELECT 'biosynthetic_genes_with_pfam' AS k, count(*) AS n FROM bpf_ids;
-- join rate by gene kind (the review asked for core and additional genes to be reported separately)
SELECT b.gene_kind, count(DISTINCT b.gene_id) AS genes, count(DISTINCT i.gene_id) AS with_pfam,
       round(100.0 * count(DISTINCT i.gene_id) / count(DISTINCT b.gene_id), 2) AS pct_with_pfam
FROM bio b LEFT JOIN bpf_ids i USING (gene_id) GROUP BY 1 ORDER BY genes DESC;
SELECT pfam_id, count(DISTINCT protein_id) AS genes FROM bpf
 WHERE pfam_id IN ('Terpene_syn_C_2','Terpene_synth_C','polyprenyl_synt','SQHop_cyclase_C','SQHop_cyclase_N','Prenyltrans','Trp_DMAT','Lycopene_cycl')
 GROUP BY 1 ORDER BY genes DESC;
