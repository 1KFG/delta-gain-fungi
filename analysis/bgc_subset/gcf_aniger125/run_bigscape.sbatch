#!/usr/bin/bash -l
#SBATCH -p highclock -N 1 -n 1 -c 16 --mem 96gb --time 24:00:00
#SBATCH --out /bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi_wt_realdata/analysis/bgc_subset/gcf_aniger125/logs/bigscape.%A.log
# BiG-SCAPE 2.0.3 on the antiSMASH region GenBank files of the 125 A. niger genomes (EBC request ebc-claude-063, optional item).
# Same settings as gcf_panel67: --classify legacy --legacy-weights, four cutoffs, singletons included, no MIBiG reference set.
set -euo pipefail
module use /rhome/jstajich/local_modules
module load bigscape/2.0.3
G=/bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi_wt_realdata/analysis/bgc_subset/gcf_aniger125
mkdir -p $G/bigscape_input
for d in $G/gbk/*/; do g=$(basename $d); for f in $d*.region*.gbk; do ln -sf $f $G/bigscape_input/${g}__$(basename $f); done; done
echo "input files: $(ls $G/bigscape_input | wc -l)"
bigscape cluster -i $G/bigscape_input -o $G/bigscape_out -p $PFAM_DB/Pfam-A.hmm --input-mode flat \
  --record-type region --classify legacy --legacy-weights --include-singletons \
  --gcf-cutoffs 0.25,0.30,0.35,0.40 -c ${SLURM_CPUS_ON_NODE:-16} -l aniger125 --no-trees
