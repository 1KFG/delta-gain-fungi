-- ingroup: Mucoromycota(+Mortierella, Glomero, Calcarisporiella), Zoopagomycota-sensu-lato, Chytrid-sensu-lato. <=3 per genus by BUSCO.
-- outgroup: Rozello, Aphelid, Sanchytrio (all) + best-BUSCO genome per 6 Dikarya subphyla.
create temp table g as select * from read_csv('/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/seqdb/genomes.tsv', delim='\t', header=false, columns={'LOCUSTAG':'VARCHAR','out':'VARCHAR','prot':'VARCHAR','cds':'VARCHAR'});
create temp table s as
select sp.LOCUSTAG, sp.ASMID, sp.PHYLUM, sp.SUBPHYLUM, sp.CLASS, sp."ORDER", sp.FAMILY, sp.GENUS, sp.SPECIES, sp.STRAIN, b.complete_pct, g.out, g.prot
from '/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/tables/species.parquet' sp join g using (LOCUSTAG)
left join '/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/tables/busco_genome.parquet' b using (ASMID);
create temp table ing as
select *, 'ingroup' grp, row_number() over (partition by GENUS order by complete_pct desc nulls last, ASMID) rn from s
where SUBPHYLUM in ('Mucoromycotina','Mortierellomycotina','Glomeromycotina','Calcarisporiellomycotina',
  'Zoopagomycotina','Kickxellomycotina','Entomophthoromycotina','Basidiobolomycotina',
  'Chytridiomycotina','Blastocladiomycotina','Neocallimastigomycotina','Monoblepharidomycotina','Hyaloraphidiomycotina','Olpidiomycotina');
create temp table out1 as select *, 'outgroup_early' grp, 1 rn from s where SUBPHYLUM in ('Rozellomycotina','Aphelidiomycotina','Sanchytriomycotina');
create temp table out2 as select * from (select *, 'outgroup_dikarya' grp, row_number() over (partition by SUBPHYLUM order by complete_pct desc nulls last, ASMID) rn from s
  where SUBPHYLUM in ('Pezizomycotina','Saccharomycotina','Taphrinomycotina','Agaricomycotina','Pucciniomycotina','Ustilaginomycotina')) where rn=1;
copy (
 select LOCUSTAG, out genome_tag, prot protein_file, grp, PHYLUM, SUBPHYLUM, CLASS, "ORDER", FAMILY, GENUS, SPECIES, STRAIN, ASMID, complete_pct busco_complete_pct from ing where rn<=3
 union all select LOCUSTAG, out, prot, grp, PHYLUM, SUBPHYLUM, CLASS, "ORDER", FAMILY, GENUS, SPECIES, STRAIN, ASMID, complete_pct from out1
 union all select LOCUSTAG, out, prot, grp, PHYLUM, SUBPHYLUM, CLASS, "ORDER", FAMILY, GENUS, SPECIES, STRAIN, ASMID, complete_pct from out2
 order by grp desc, PHYLUM, SUBPHYLUM, GENUS
) to 'taxa.tsv' (header, delimiter '\t');
