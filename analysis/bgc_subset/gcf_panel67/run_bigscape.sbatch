#!/usr/bin/bash -l
#SBATCH -p highclock -N 1 -n 1 -c 16 --mem 64gb --time 12:00:00
#SBATCH --out /bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi_wt_realdata/analysis/bgc_subset/gcf_panel67/logs/bigscape.%A.log
# BiG-SCAPE 2.0.3 on the 4,412 antiSMASH region GenBank files of the 67 panel genomes (EBC request ebc-claude-063).
# Input files are symlinks named <LOCUSTAG>__<record>.regionNNN.gbk (flat). No MIBiG reference set (needs a download).
# --classify legacy + --legacy-weights = BiG-SCAPE v1 classes and class-based weights; four cutoffs side by side, none tuned.
set -euo pipefail
module use /rhome/jstajich/local_modules
module load bigscape/2.0.3
G=/bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi_wt_realdata/analysis/bgc_subset/gcf_panel67
bigscape --version
bigscape cluster -i $G/bigscape_input -o $G/bigscape_out -p $PFAM_DB/Pfam-A.hmm --input-mode flat \
  --record-type region --classify legacy --legacy-weights --include-singletons \
  --gcf-cutoffs 0.25,0.30,0.35,0.40 -c ${SLURM_CPUS_ON_NODE:-16} -l panel67 --no-trees
