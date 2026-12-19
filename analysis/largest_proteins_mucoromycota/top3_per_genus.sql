-- one genome per genus: highest BUSCO complete_pct, then fewest contigs, then ASMID
create temp table sp as
select s.*, b.complete_pct, a.contig_count,
  row_number() over (partition by s.GENUS order by b.complete_pct desc nulls last, a.contig_count asc nulls last, s.ASMID) rn,
  count(*) over (partition by s.GENUS) n_genomes_in_genus
from '/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/tables/species.parquet' s
left join '/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/tables/busco_genome.parquet' b using (ASMID)
left join '/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/tables/asm_stats.parquet' a using (ASMID)
where s.SUBPHYLUM in ('Mucoromycotina','Mortierellomycotina');
create temp table pick as select * from sp where rn=1;
create temp table gp as
select split_part(gene_id,'_',1) LOCUSTAG, protein_id, length from '/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/tables/gene_proteins.parquet'
where split_part(gene_id,'_',1) in (select LOCUSTAG from pick);
copy (
 select p.SUBPHYLUM, p.GENUS, p.SPECIES, p.STRAIN, p.ASMID, p.LOCUSTAG, p.complete_pct busco_complete_pct,
        p.contig_count, p.n_genomes_in_genus, g.rank, g.protein_id, g.length aa_length
 from pick p join (select *, row_number() over (partition by LOCUSTAG order by length desc, protein_id) rank from gp) g using (LOCUSTAG)
 where g.rank<=3 order by p.SUBPHYLUM, p.GENUS, g.rank
) to 'top3_per_genus.tsv' (header, delimiter '\t');
