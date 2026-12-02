#!/usr/bin/bash -l
#SBATCH -p highclock -c 32 -N 1 -n 1 --mem 64gb --time 12:00:00
#SBATCH --out candidate_search/mycosporine/logs/place.%A.log
# Tree placement: Phaffia references, older queries, cyanobacterial references and decoys with best-hit-per-genome fungal hits.
set -euo pipefail
module load samtools/1.19.2 mafft/7.505 fasttree/2.1.11 clipkit/1.3.0
D=$PWD/candidate_search/mycosporine   # run from analysis/pathway_census
R=$PWD/results/mycosporine_candidates
REF=$PWD/refs/mycosporine
DB=/bigdata/stajichlab/shared/projects/Mycosporine/db/fungi_5k.fasta
CPU=${SLURM_CPUS_ON_NODE:-32}
/usr/bin/python3.12 $D/summarise.py $R
/usr/bin/python3.12 $D/pick_tips.py $R 800
for fam in DDGS OMT ATPG; do
  samtools faidx $DB -r $R/tips_$fam.ids > $R/tips_$fam.faa
  case $fam in DDGS) step=ddgs;; OMT) step=omt;; ATPG) step=atp_grasp_ligase;; esac
  cat $R/queries.faa $REF/$step.faa $REF/decoys/$step.faa $R/tips_$fam.faa > $R/tree_$fam.in.faa
  mafft --auto --thread $CPU --quiet $R/tree_$fam.in.faa > $R/tree_$fam.aln.faa
  clipkit $R/tree_$fam.aln.faa -m smart-gap -o $R/tree_$fam.clip.faa >/dev/null
  FastTree -lg -quiet $R/tree_$fam.clip.faa > $R/tree_$fam.nwk
  test -s $R/tree_$fam.nwk
done
ls -la $R
