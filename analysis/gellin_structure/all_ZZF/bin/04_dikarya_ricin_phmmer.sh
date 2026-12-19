#!/usr/bin/bash -l
# Gellin queries (Mucor, Podila, Entomortierella, Cladochytrium) vs Agaricomycotina + Pezizomycotina proteins that carry a Pfam ricin domain.
module load duckdb
module load htslib
module load samtools
module load hmmer/3.4
G=/bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi/analysis/gellin_structure
O=$G/all_ZZF/dikarya_ricin; mkdir -p $O; cd $O
duckdb -csv -noheader -c "copy (select loc, protein_id, SUBPHYLUM, GENUS, length, ncopy from '$G/all_ZZF/ricin_proteins_annot.parquet'
  where SUBPHYLUM in ('Agaricomycotina','Pezizomycotina')) to 'targets_ids.tsv' (delimiter '\t', header false)"        # 44,024 proteins
# queries.faa: KAF1799416.1 (Mucor lusitanicus), KFH74046.1 (Podila verticillata) from ../../four.fa; F8E71BEC_003075-T1 and F3B19FD7_013580-T1 from ../../new_gellins.fa
/usr/bin/python3.12 -I extract.py                      # samtools faidx per genome -> targets.faa (42,227 of 44,024 extracted)
phmmer --cpu 4 --noali -E 10 --tblout ph.tbl queries.faa targets.faa > ph.out
grep -v '^#' ph.tbl | awk 'BEGIN{OFS="\t"}{print $3,$1,$5,$6}' > ph_hits.tsv   # then joined to taxonomy with duckdb -> ph_hits_annot.tsv
