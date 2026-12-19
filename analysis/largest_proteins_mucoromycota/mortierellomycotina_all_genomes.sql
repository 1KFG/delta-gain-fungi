create temp table sp as
select s.*, b.complete_pct, a.contig_count from '/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/tables/species.parquet' s
left join '/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/tables/busco_genome.parquet' b using (ASMID) left join '/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/tables/asm_stats.parquet' a using (ASMID)
where s.SUBPHYLUM='Mortierellomycotina';
create temp table gp as select split_part(gene_id,'_',1) LOCUSTAG, protein_id, length from '/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/tables/gene_proteins.parquet'
 where split_part(gene_id,'_',1) in (select LOCUSTAG from sp);
create temp table top as
select p.GENUS,p.SPECIES,p.STRAIN,p.ASMID,p.LOCUSTAG,p.complete_pct busco_complete_pct,p.contig_count,g.rank,g.protein_id,g.length aa_length
from sp p join (select *, row_number() over (partition by LOCUSTAG order by length desc, protein_id) rank from gp) g using(LOCUSTAG) where g.rank<=3;
create temp table pf as select protein_id, string_agg(pfam_id,' > ' order by ali_from) filter (where domain_i_evalue<=1e-5) pfam_domains_e5
 from '/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/tables/pfam.parquet' where protein_id in (select protein_id from top) group by protein_id;
create temp table spb as select protein_id, protein_name sp_protein, round(pident_x10/10.0,1) sp_pident, round(qcov_x10/10.0,1) sp_qcov
 from '/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/tables/swissprot_best.parquet' where protein_id in (select protein_id from top);
copy (select t.*, pf.pfam_domains_e5, spb.sp_protein, spb.sp_pident, spb.sp_qcov from top t left join pf using(protein_id) left join spb using(protein_id)
 order by GENUS, SPECIES, ASMID, rank) to 'mortierellomycotina_top3_all_genomes.tsv' (header, delimiter '\t');
