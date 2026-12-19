#!/usr/bin/bash -l
# Collate per-genome phmmer tables (../tbl/*.tbl) and add taxonomy, protein length and Pfam ricin copy number.
module load duckdb
D=/bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi/analysis/gellin_structure/all_ZZF
T=/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/tables
cd $D
for f in tbl/*.tbl; do grep -v '^#' $f | awk 'BEGIN{OFS="\t"}{print $3,$1,$5,$6}'; done > phmmer_hits_raw.tsv   # query, target, E (-Z 1e7), score
duckdb -csv -c "
create temp table h as select * from read_csv('phmmer_hits_raw.tsv',delim='\t',header=false,columns={'query':'VARCHAR','protein_id':'VARCHAR','evalue':'DOUBLE','score':'DOUBLE'});
create temp table len as select protein_id, length from '$T/gene_proteins.parquet' where split_part(gene_id,'_',1) in
  (select LOCUSTAG from read_csv('targets.tsv',delim='\t',header=false,columns={'LOCUSTAG':'VARCHAR','a':'VARCHAR','b':'VARCHAR','c':'VARCHAR','d':'VARCHAR','e':'VARCHAR','f':'VARCHAR'}));
create temp table rc as select protein_id, ncopy from 'ricin_proteins_annot.parquet';
copy (select h.query, h.protein_id, split_part(h.protein_id,'_',1) LOCUSTAG, s.SUBPHYLUM, s.GENUS, s.SPECIES, len.length aa,
  coalesce(rc.ncopy,0) ricin_domains_pfam, h.evalue, h.score from h join len using(protein_id)
  join '$T/species.parquet' s on s.LOCUSTAG=split_part(h.protein_id,'_',1) left join rc using(protein_id) order by h.query, h.evalue)
  to 'phmmer_hits_annot.tsv' (header, delimiter '\t');"
