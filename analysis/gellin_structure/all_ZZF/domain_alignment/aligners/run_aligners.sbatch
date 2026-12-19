#!/bin/bash
#SBATCH -p short -c 8 --mem=16g --time=02:00:00 -J gll_aligners
#SBATCH --out=/bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi/analysis/gellin_structure/all_ZZF/domain_alignment/logs/aligners_%j.log
D=/bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi/analysis/gellin_structure/all_ZZF/domain_alignment
cd $D/aligners
IN=$D/gll_domains_87.faa
module load mafft/7.505
t(){ /usr/bin/time -f "$1 %e s" "${@:2}" ; }
( time mafft --auto --thread 8 $IN > mafft_auto.afa ) 2>&1 | grep real | sed 's/^/mafft_auto /'
( time mafft --localpair --maxiterate 1000 --thread 8 $IN > mafft_linsi.afa ) 2>&1 | grep real | sed 's/^/mafft_linsi /'
module unload mafft/7.505
module load famsa/2.4.1
( time famsa -t 8 $IN famsa.afa ) 2>&1 | grep real | sed 's/^/famsa /'
module unload famsa/2.4.1
module load muscle/5.3
( time muscle -align $IN -output muscle5_ppp.afa -threads 8 ) 2>&1 | grep real | sed 's/^/muscle5_ppp /'
( time muscle -super5 $IN -output muscle5_super5.afa -threads 8 ) 2>&1 | grep real | sed 's/^/muscle5_super5 /'
