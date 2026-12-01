-- Contig-edge and unannotated-region summaries for the v5 snapshot (antismash_v5_20261127).
-- Run by region_summaries.py; each "-- name:" block is one query, written to <name>.csv.
-- Tables the runner defines first:
--   R  = regions_v5.tsv.gz joined to genomes_v5.tsv.gz (phylum, class, order, genus), genome = LOCUSTAG
--   G  = core-gene smCOG signature per region (from bgc_cluster_gene.parquet)
-- "unannotated" = evidence_class = 'none' (no MIBiG hit of similarity 1 or higher among the kept hits).

-- name: edge_overall
SELECT count(*) regions, sum(contig_edge::int) on_edge, round(100.0*avg(contig_edge::int),1) pct_edge,
       count(DISTINCT genome) genomes, count(DISTINCT genome) FILTER (WHERE contig_edge) genomes_with_edge_region
FROM R;

-- name: edge_by_evidence_class
SELECT evidence_class, count(*) regions, sum(contig_edge::int) on_edge, round(100.0*avg(contig_edge::int),1) pct_edge,
       median(length) median_len_bp, median(length) FILTER (WHERE contig_edge) median_len_edge,
       median(length) FILTER (WHERE NOT contig_edge) median_len_not_edge
FROM R GROUP BY 1 ORDER BY 2 DESC;

-- name: edge_by_phylum
SELECT phylum, count(*) regions, sum(contig_edge::int) on_edge, round(100.0*avg(contig_edge::int),1) pct_edge, count(DISTINCT genome) genomes
FROM R GROUP BY 1 HAVING count(*) >= 500 ORDER BY 2 DESC;

-- name: edge_by_class
SELECT phylum, class, count(*) regions, sum(contig_edge::int) on_edge, round(100.0*avg(contig_edge::int),1) pct_edge, count(DISTINCT genome) genomes
FROM R GROUP BY 1,2 HAVING count(*) >= 2000 ORDER BY 3 DESC;

-- name: edge_by_category
SELECT categories, count(*) regions, sum(contig_edge::int) on_edge, round(100.0*avg(contig_edge::int),1) pct_edge,
       median(length) median_len_bp
FROM R GROUP BY 1 HAVING count(*) >= 3000 ORDER BY 2 DESC;

-- name: edge_per_genome_distribution
WITH g AS (SELECT genome, count(*) n, avg(contig_edge::int) f FROM R GROUP BY 1)
SELECT count(*) genomes, round(quantile_cont(f,0.25),3) q25, round(quantile_cont(f,0.5),3) median, round(quantile_cont(f,0.75),3) q75, round(quantile_cont(f,0.9),3) q90,
       count(*) FILTER (WHERE f>=0.5) genomes_ge50pct_edge, count(*) FILTER (WHERE f>=0.5 AND n>=5) genomes_ge50pct_edge_min5regions,
       sum(n) FILTER (WHERE f>=0.5) regions_in_those, count(*) FILTER (WHERE f=0) genomes_no_edge_region,
       round(corr(n, f),3) corr_regions_vs_edge_fraction
FROM g;

-- name: edge_effect_on_counts_by_phylum
WITH g AS (SELECT genome, phylum, count(*) n_all, count(*) FILTER (WHERE NOT contig_edge) n_complete FROM R GROUP BY 1,2)
SELECT phylum, count(*) genomes, median(n_all) median_regions_all, median(n_complete) median_regions_without_edge,
       round(100.0*(1 - sum(n_complete)*1.0/sum(n_all)),1) pct_regions_removed
FROM g GROUP BY 1 HAVING count(*) >= 50 ORDER BY 2 DESC;

-- name: edge_known_multigene
SELECT contig_edge, count(*) known_multigene_regions FROM R WHERE evidence_class='known_multigene' GROUP BY 1 ORDER BY 1;

-- name: none_overall
SELECT count(*) FILTER (WHERE evidence_class='none') none_regions, count(*) regions,
       round(100.0*avg((evidence_class='none')::int),1) pct_none,
       count(DISTINCT genome) FILTER (WHERE evidence_class='none') genomes_with_none,
       count(DISTINCT species) FILTER (WHERE evidence_class='none') species_with_none,
       count(DISTINCT genus) FILTER (WHERE evidence_class='none') genera_with_none,
       count(DISTINCT species) species_all
FROM R;

-- name: none_by_phylum
SELECT phylum, count(*) regions, count(*) FILTER (WHERE evidence_class='none') none_regions,
       round(100.0*avg((evidence_class='none')::int),1) pct_none, count(DISTINCT genome) genomes,
       round(count(*) FILTER (WHERE evidence_class='none')*1.0/count(DISTINCT genome),1) none_per_genome
FROM R GROUP BY 1 HAVING count(*) >= 500 ORDER BY 3 DESC;

-- name: none_by_class
SELECT phylum, class, count(*) regions, count(*) FILTER (WHERE evidence_class='none') none_regions,
       round(100.0*avg((evidence_class='none')::int),1) pct_none, count(DISTINCT genome) genomes,
       round(count(*) FILTER (WHERE evidence_class='none')*1.0/count(DISTINCT genome),1) none_per_genome
FROM R GROUP BY 1,2 HAVING count(*) >= 2000 ORDER BY 4 DESC;

-- name: none_by_category
SELECT categories, count(*) regions, count(*) FILTER (WHERE evidence_class='none') none_regions,
       round(100.0*avg((evidence_class='none')::int),1) pct_none,
       count(DISTINCT genome) FILTER (WHERE evidence_class='none') genomes, count(DISTINCT species) FILTER (WHERE evidence_class='none') species,
       count(DISTINCT genus) FILTER (WHERE evidence_class='none') genera,
       median(length) FILTER (WHERE evidence_class='none') median_len_bp, median(n_biosynthetic) FILTER (WHERE evidence_class='none') median_core_genes,
       round(100.0*avg(contig_edge::int) FILTER (WHERE evidence_class='none'),1) pct_edge
FROM R GROUP BY 1 HAVING count(*) FILTER (WHERE evidence_class='none') >= 1000 ORDER BY 3 DESC;

-- name: none_by_products
SELECT products, count(*) regions, count(*) FILTER (WHERE evidence_class='none') none_regions,
       round(100.0*avg((evidence_class='none')::int),1) pct_none,
       count(DISTINCT genome) FILTER (WHERE evidence_class='none') genomes, count(DISTINCT species) FILTER (WHERE evidence_class='none') species,
       count(DISTINCT genus) FILTER (WHERE evidence_class='none') genera,
       median(length) FILTER (WHERE evidence_class='none') median_len_bp, median(n_biosynthetic) FILTER (WHERE evidence_class='none') median_core_genes,
       round(100.0*avg(contig_edge::int) FILTER (WHERE evidence_class='none'),1) pct_edge
FROM R GROUP BY 1 HAVING count(*) FILTER (WHERE evidence_class='none') >= 3000 ORDER BY 3 DESC;

-- name: none_size_distribution
SELECT CASE WHEN evidence_class='none' THEN 'none' WHEN evidence_class LIKE 'known%' THEN 'known' ELSE 'weak_or_partial' END grp,
       count(*) regions, round(quantile_cont(length,0.1)) q10, round(quantile_cont(length,0.25)) q25, round(median(length)) median,
       round(quantile_cont(length,0.75)) q75, round(quantile_cont(length,0.9)) q90, max(length) max_bp,
       median(n_biosynthetic) median_core_genes, median(n_cds) median_cds
FROM R GROUP BY 1 ORDER BY 1;

-- name: none_size_by_edge
SELECT contig_edge, count(*) none_regions, round(median(length)) median_len_bp, round(quantile_cont(length,0.9)) q90
FROM R WHERE evidence_class='none' GROUP BY 1 ORDER BY 1;

-- name: none_species_breadth_by_category
-- For each broad category: species with at least one unannotated region of it, and how many of those species have it in
-- all / most genomes (species with 5 or more genomes only).
WITH sp AS (SELECT species, count(DISTINCT genome) n_genomes FROM R GROUP BY 1 HAVING count(DISTINCT genome) >= 5),
cat AS (SELECT DISTINCT genome, species, categories FROM R WHERE evidence_class='none'),
prev AS (SELECT c.categories, c.species, count(DISTINCT c.genome)*1.0/s.n_genomes p, s.n_genomes
         FROM cat c JOIN sp s USING (species) GROUP BY c.categories, c.species, s.n_genomes)
SELECT categories, count(*) species_ge5genomes_carrying, round(median(p),2) median_within_species_prevalence,
       count(*) FILTER (WHERE p>=0.9) species_core_ge90pct, count(*) FILTER (WHERE p<0.2) species_sporadic_lt20pct,
       (SELECT count(*) FROM sp) species_ge5genomes_total
FROM prev GROUP BY 1 HAVING count(*) >= 50 ORDER BY 2 DESC;

-- name: signature_uniqueness
-- Region signature = products + sorted distinct smCOG ids of the core (gene_kind='biosynthetic') genes, 'none' when a core
-- gene has no smCOG. Counts for unannotated regions only.
WITH s AS (SELECT genome, species, genus, products, sig FROM R JOIN G USING (genome, record, region) WHERE evidence_class='none'),
t AS (SELECT products || '|' || sig AS sg, count(*) n_regions, count(DISTINCT genome) n_genomes, count(DISTINCT species) n_species, count(DISTINCT genus) n_genera FROM s GROUP BY 1)
SELECT count(*) distinct_signatures, sum(n_regions) regions,
       count(*) FILTER (WHERE n_genomes=1) in_1_genome, sum(n_regions) FILTER (WHERE n_genomes=1) regions_in_1_genome_sigs,
       count(*) FILTER (WHERE n_species=1) in_1_species, sum(n_regions) FILTER (WHERE n_species=1) regions_in_1_species_sigs,
       count(*) FILTER (WHERE n_species>=10) in_ge10_species, sum(n_regions) FILTER (WHERE n_species>=10) regions_in_ge10_species_sigs,
       count(*) FILTER (WHERE n_species>=100) in_ge100_species, sum(n_regions) FILTER (WHERE n_species>=100) regions_in_ge100_species_sigs,
       count(*) FILTER (WHERE n_genera>=10) in_ge10_genera, max(n_species) max_species_for_one_signature
FROM t;

-- name: signature_top_widespread
WITH s AS (SELECT genome, species, genus, products, sig, length FROM R JOIN G USING (genome, record, region) WHERE evidence_class='none')
SELECT products, sig, count(*) n_regions, count(DISTINCT genome) n_genomes, count(DISTINCT species) n_species, count(DISTINCT genus) n_genera, round(median(length)) median_len_bp
FROM s GROUP BY 1,2 ORDER BY n_species DESC LIMIT 20;

-- name: none_candidate_subset
-- Unannotated regions that are not on a contig edge and have 2 or more core genes, by broad category.
SELECT categories, count(*) regions, count(DISTINCT genome) genomes, count(DISTINCT species) species, count(DISTINCT genus) genera,
       round(median(length)) median_len_bp
FROM R WHERE evidence_class='none' AND NOT contig_edge AND n_biosynthetic >= 2
GROUP BY 1 HAVING count(*) >= 300 ORDER BY 2 DESC;

-- name: none_candidate_subset_total
SELECT count(*) regions, count(DISTINCT genome) genomes, count(DISTINCT species) species, count(DISTINCT genus) genera
FROM R WHERE evidence_class='none' AND NOT contig_edge AND n_biosynthetic >= 2;

-- name: none_core_gene_count
SELECT least(n_biosynthetic, 5) core_genes_capped_at_5, count(*) none_regions, round(100.0*count(*)/sum(count(*)) OVER (),1) pct
FROM R WHERE evidence_class='none' GROUP BY 1 ORDER BY 1;
