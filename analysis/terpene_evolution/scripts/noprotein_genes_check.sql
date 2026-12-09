-- Biosynthetic genes in exact-token terpene regions with no BFD gene_proteins row: are they in gene_info?
SET memory_limit='8GB';
CREATE TABLE tr AS SELECT locustag, record, region FROM read_parquet('/bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi/EBC_share/antismash_v5_20261127/bgc_cluster.parquet') WHERE list_contains(string_split(products, ';'), 'terpene');
CREATE TABLE bio AS SELECT DISTINCT g.gene_id, split_part(g.locustag,'_',1) AS genome FROM read_parquet('/bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi/EBC_share/antismash_v5_20261127/bgc_cluster_gene.parquet') g JOIN tr USING (locustag, record, region) WHERE g.gene_kind LIKE 'biosynthetic%';
CREATE TABLE np AS SELECT b.gene_id, b.genome FROM bio b WHERE NOT EXISTS (SELECT 1 FROM read_parquet('/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/tables/gene_proteins.parquet') p WHERE p.gene_id = b.gene_id);
SELECT 'no_protein_genes' AS k, count(*) AS n FROM np;
SELECT 'in_gene_info' AS k, count(*) AS n FROM np WHERE gene_id IN (SELECT gene_id FROM read_parquet('/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/tables/gene_info.parquet'));
SELECT 'genomes_affected' AS k, count(DISTINCT genome) AS n FROM np;
