SET memory_limit='8GB';
SET threads=4;
-- Why do about 6% of biosynthetic genes in exact-token terpene regions lack a Pfam row?
-- Each gene is classed as: no protein row in gene_proteins; protein row but no Pfam row; or Pfam row.
CREATE TABLE tr AS SELECT locustag, record, region FROM read_parquet('/bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi/EBC_share/antismash_v5_20261127/bgc_cluster.parquet') WHERE list_contains(string_split(products, ';'), 'terpene');
CREATE TABLE bio AS SELECT DISTINCT g.gene_id, g.gene_kind, split_part(g.locustag,'_',1) AS genome FROM read_parquet('/bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi/EBC_share/antismash_v5_20261127/bgc_cluster_gene.parquet') g JOIN tr USING (locustag, record, region) WHERE g.gene_kind LIKE 'biosynthetic%';
CREATE TABLE gp AS SELECT DISTINCT g.gene_id FROM read_parquet('/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/tables/gene_proteins.parquet') g JOIN bio ON g.gene_id = bio.gene_id;
CREATE TABLE pf AS SELECT DISTINCT bio.gene_id FROM read_parquet('/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/tables/pfam.parquet') p JOIN bio ON p.protein_id = bio.gene_id || '-T1';
CREATE TABLE cls AS SELECT b.gene_id, b.genome, b.gene_kind,
  CASE WHEN pf.gene_id IS NOT NULL THEN 'pfam' WHEN gp.gene_id IS NOT NULL THEN 'protein_no_pfam' ELSE 'no_protein_row' END AS cls
FROM bio b LEFT JOIN pf USING (gene_id) LEFT JOIN gp USING (gene_id);
SELECT cls, count(*) AS n, round(100.0*count(*)/sum(count(*)) OVER (),2) AS pct FROM cls GROUP BY 1 ORDER BY n DESC;
SELECT gene_kind, cls, count(*) AS n FROM cls GROUP BY 1,2 ORDER BY 1,3 DESC;
SELECT 'genomes_with_missing' AS k, count(DISTINCT genome) AS n FROM cls WHERE cls <> 'pfam';
SELECT genome, count(*) AS missing FROM cls WHERE cls <> 'pfam' GROUP BY 1 ORDER BY 2 DESC LIMIT 15;
