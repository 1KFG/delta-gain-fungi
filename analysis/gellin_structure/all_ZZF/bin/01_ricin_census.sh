#!/usr/bin/bash -l
# Pfam ricin-B census over all BFD proteins. Domain hits at i-evalue <= 1e-5.
module load duckdb
D=/bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi/analysis/gellin_structure/all_ZZF
T=/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/tables
cd $D
duckdb -csv -c "
create temp table rb as select protein_id, pfam_id, pfam_acc, ali_from, ali_to, domain_i_evalue from '$T/pfam.parquet'
  where pfam_id in ('Ricin_B_lectin','RicinB_lectin_2') and domain_i_evalue<=1e-5;
copy rb to 'ricin_domains.parquet' (format parquet);
create temp table p as select protein_id,
  greatest(count(*) filter (where pfam_id='Ricin_B_lectin'), count(*) filter (where pfam_id='RicinB_lectin_2')) ncopy from rb group by 1;
create temp table q as select p.*, g.length, split_part(p.protein_id,'_',1) loc from p join '$T/gene_proteins.parquet' g using(protein_id);
copy (select q.*, s.PHYLUM, s.SUBPHYLUM, s.CLASS, s.GENUS from q join '$T/species.parquet' s on s.LOCUSTAG=q.loc) to 'ricin_proteins_annot.parquet' (format parquet);"
