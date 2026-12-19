create temp table top as select * from 'top3_per_genus.tsv';
create temp table pf as
select protein_id, count(*) n_domains,
  string_agg(pfam_id, ' > ' order by ali_from) filter (where domain_i_evalue<=1e-5) domains_ordered
from '/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/tables/pfam.parquet' where protein_id in (select protein_id from top) group by protein_id;
create temp table sp as
select protein_id, protein_name sp_protein, accession sp_acc, round(pident_x10/10.0,1) sp_pident,
  round(qcov_x10/10.0,1) sp_qcov, neg_log10_evalue sp_neglog10_evalue
from '/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/tables/swissprot_best.parquet' where protein_id in (select protein_id from top);
copy (select t.*, pf.n_domains pfam_hits, pf.domains_ordered pfam_domains_e5, sp.sp_protein, sp.sp_acc, sp.sp_pident, sp.sp_qcov, sp.sp_neglog10_evalue
 from top t left join pf using(protein_id) left join sp using(protein_id)
 order by SUBPHYLUM, GENUS, rank) to 'top3_per_genus_annotated.tsv' (header, delimiter '\t');
