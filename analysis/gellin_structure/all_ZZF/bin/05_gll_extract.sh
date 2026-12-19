#!/usr/bin/bash -l
# Clean the Gll hmmsearch shards. search_gll.py piped hmmsearch stdout (text report) AND --domtblout into the same stream,
# so each shard has both. Domain-table rows are the lines with >=22 fields whose 4th field is the HMM name.
module load duckdb
D=/bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi/analysis/gellin_structure/all_ZZF/gll_bfd_wide
T=/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/tables
cd $D
cat shards/*.domtbl | awk '$4=="Gll" && NF>=22 {print $1"\t"$3"\t"$12"\t"$13"\t"$14"\t"$16"\t"$17"\t"$18"\t"$19}' > gll_domains_all.tsv
# columns: protein, target length, c-Evalue, i-Evalue, score, hmm_from, hmm_to, ali_from, ali_to   (E-values use -Z = --domZ = 253,877,499)
duckdb -csv -c "
create temp table d as select * from read_csv('gll_domains_all.tsv',delim='\t',header=false,columns={'protein_id':'VARCHAR','aa':'BIGINT','cE':'DOUBLE','iE':'DOUBLE','score':'DOUBLE','hf':'INT','ht':'INT','af':'INT','at':'INT'});
create temp table p as select protein_id, any_value(aa) aa, count(*) filter (where iE<=1e-3) n_gll_1e3, count(*) filter (where iE<=1e-5) n_gll_1e5,
  count(*) filter (where iE<=1e-10) n_gll_1e10, min(iE) best_iE from d group by 1;
copy (select p.*, split_part(protein_id,'_',1) LOCUSTAG, s.PHYLUM, s.SUBPHYLUM, s.CLASS, s.GENUS, s.SPECIES from p
  join '$T/species.parquet' s on s.LOCUSTAG=split_part(protein_id,'_',1) order by n_gll_1e3 desc, aa desc) to 'gll_proteins_annot.tsv' (header, delimiter '\t');"
