-- One row per genome for the kingdom-wide model (PLAN.md §2b).
-- Offset: contig_count from asm_stats (joined on the first two underscore fields of the assembly ID).
-- Traits: exact-token terpene regions (v5), TPS-type Pfam genes (Terpene_syn_C_2, Terpene_synth_C), SQHop Pfam genes.
-- has_bfd_genes = genome has rows in BFD gene_info (977 v5 genomes did not, 2026-12-02).
SET memory_limit='8GB'; SET threads=4;
CREATE TABLE g AS SELECT genome, phylum, class, "order", family, genus, species, transl_table, assembly,
  array_to_string(list_slice(string_split(assembly,'_'),1,2),'_') AS asm_key
  FROM read_csv('/bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi/EBC_share/antismash_v5_20261127/genomes_v5.tsv.gz', delim='\t', header=true, all_varchar=true);
CREATE TABLE asm AS SELECT array_to_string(list_slice(string_split(ASMID,'_'),1,2),'_') AS asm_key, max(contig_count) AS contig_count FROM read_parquet('/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/tables/asm_stats.parquet') GROUP BY 1;
CREATE TABLE tr AS SELECT split_part(locustag,'_',1) AS genome, count(*) AS n_terp_regions FROM read_parquet('/bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi/EBC_share/antismash_v5_20261127/bgc_cluster.parquet') WHERE list_contains(string_split(products,';'),'terpene') GROUP BY 1;
CREATE TABLE pf AS SELECT split_part(protein_id,'_',1) AS genome, pfam_id, count(DISTINCT protein_id) AS n FROM read_parquet('/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/tables/pfam.parquet') WHERE protein_id LIKE '%-T1' AND domain_i_evalue < 1e-5 AND pfam_id IN ('Terpene_syn_C_2','Terpene_synth_C','SQHop_cyclase_C','SQHop_cyclase_N') GROUP BY 1,2;
CREATE TABLE gi AS SELECT DISTINCT split_part(gene_id,'_',1) AS genome FROM read_parquet('/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/tables/gene_info.parquet');
COPY (
  SELECT g.genome, g.phylum, g.class, g."order", g.family, g.genus, g.species, g.transl_table, g.assembly,
    a.contig_count,
    coalesce(tr.n_terp_regions,0) AS n_terp_regions,
    coalesce(sum(pf.n) FILTER (WHERE pf.pfam_id IN ('Terpene_syn_C_2','Terpene_synth_C')),0) AS n_tps_pfam_genes,
    coalesce(sum(pf.n) FILTER (WHERE pf.pfam_id LIKE 'SQHop%'),0) AS n_sqhop_pfam_genes,
    (gi.genome IS NOT NULL) AS has_bfd_genes
  FROM g LEFT JOIN asm a USING (asm_key) LEFT JOIN tr USING (genome) LEFT JOIN pf USING (genome) LEFT JOIN gi USING (genome)
  GROUP BY ALL ORDER BY g.genome
) TO 'results/genome_table.tsv' (DELIMITER '\t', HEADER);
