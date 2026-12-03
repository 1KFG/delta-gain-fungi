-- Subtype labels (antiSMASH rule-based names) on biosynthetic genes in exact-token terpene regions.
-- v1 used products LIKE '%terpene%'. This recount uses the exact token (2026-12-02).
CREATE TABLE tr AS SELECT locustag, record, region FROM read_parquet('/bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi/EBC_share/antismash_v5_20261127/bgc_cluster.parquet') WHERE list_contains(string_split(products, ';'), 'terpene');
CREATE TABLE tg AS SELECT DISTINCT g.gene_id, g.functions FROM read_parquet('/bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi/EBC_share/antismash_v5_20261127/bgc_cluster_gene.parquet') g JOIN tr USING (locustag, record, region) WHERE g.gene_kind LIKE 'biosynthetic%';
SELECT 'biosynthetic_genes' AS k, count(*) AS n FROM tg;
SELECT regexp_extract(trim(f), ':\s*(.*)$', 1) AS subtype, count(DISTINCT tg.gene_id) AS genes
FROM tg, unnest(string_split(tg.functions, '|')) AS t(f)
WHERE f LIKE 'biosynthetic (rule-based-clusters) terpene:%'
GROUP BY 1 ORDER BY genes DESC;
