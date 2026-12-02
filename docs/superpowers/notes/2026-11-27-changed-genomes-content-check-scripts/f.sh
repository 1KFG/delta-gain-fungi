#!/bin/bash
#SBATCH -p intel -c 1 --mem=2G -t 00:30:00 -J ccfind -o /bigdata/stajichlab/shared/projects/BFD/tmp_ccheck_20261127/ccfind.log
find -L /bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/genome_annotation -maxdepth 3 -name "*.proteins.fa.gz" -newermt 2026-11-07 -printf "%TY-%Tm-%TdT%TH:%TM:%TS\t%s\t%p\n" > /bigdata/stajichlab/shared/projects/BFD/tmp_ccheck_20261127/newer2.tsv
