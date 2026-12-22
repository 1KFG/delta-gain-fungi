#!/bin/bash -l
# Build targets.tsv. Rule: all Chytridiomycota + Blastocladiomycota; one genome per genus
# (highest BUSCO, then N50) for Zoopagomycota s.l., Glomeromycota, Mortierellomycota;
# plus every Mortierellomycotina genome with no >=3-Gll-domain protein.
set -eo pipefail
D=${1:?usage: 01_select_targets.sh <tblastn_fn dir>}
R=/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs
module load duckdb
duckdb <<SQL
create table g as select LOCUSTAG, max(n_gll_1e3) max_gll, sum((n_gll_1e3>=3)::int) n_gellin
 from read_csv('$D/../all_ZZF/gll_bfd_wide/gll_proteins_annot.tsv',delim='\t',header=true) group by 1;
create table p as select column0 LOCUSTAG, column1 outname from read_csv('$R/seqdb/genomes.tsv',delim='\t',header=false);
create table t as select s.ASMID,s.LOCUSTAG,s.PHYLUM,s.SUBPHYLUM,s."ORDER" ord,s.GENUS,s.SPECIES,s.STRAIN,
  a.total_length_bp bp,a.contig_count contigs,a.N50_bp n50,b.complete_pct busco,b.fragmented_pct busco_frag,
  coalesce(g.max_gll,0) prot_max_gll, coalesce(g.n_gellin,0) prot_n_gellin, p.outname
 from '$R/tables/species.parquet' s left join '$R/tables/asm_stats.parquet' a using(ASMID)
 left join '$R/tables/busco_genome.parquet' b using(ASMID) left join g using(LOCUSTAG) left join p using(LOCUSTAG);
create table r as select *, row_number() over (partition by PHYLUM,GENUS order by busco desc nulls last,n50 desc nulls last,ASMID) rk from t;
copy (select * exclude rk, case when PHYLUM in ('Chytridiomycota','Blastocladiomycota') then 'focal'
   when rk=1 then 'genus_sample' else 'mortierello_no_gellin' end why from r
 where PHYLUM in ('Chytridiomycota','Blastocladiomycota')
  or (rk=1 and PHYLUM in ('Zoopagomycota','Kickxellomycota','Entomophthoromycota','Basidiobolomycota','Glomeromycota','Mortierellomycota'))
  or (SUBPHYLUM='Mortierellomycotina' and prot_n_gellin=0)
 order by PHYLUM,GENUS,ASMID) to '$D/targets.tsv' (delim '\t',header);
SQL
