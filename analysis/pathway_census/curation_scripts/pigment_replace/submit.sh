#!/bin/bash
# From analysis/pathway_census. usage: submit.sh [tree ...]  (all trees if none). Submits main and control job per tree.
set -euo pipefail
# search start (sacct, first chunk job start) per search folder; protein files rewritten after it are read from seqdb
declare -A START=([ggpp_floor150]=2026-11-23T10:20:31 [astaxanthin_floor300]=2026-11-23T10:21:27 [melanin_myco_full]=2026-11-24T10:26:46)
export PC_ROOT=$PWD
sel=" $* "
tail -n +2 curation_scripts/pigment_replace/trees.tsv | while IFS=$'\t' read -r tree pathway step src sname ssrc cpus mem; do
  [ "$sel" = "  " ] || [[ "$sel" == *" $tree "* ]] || continue
  for ctrl in ${CTRLS:-0 1}; do
    sfx=""; [ $ctrl = 1 ] && sfx=_ctrl; d=$PWD/results/step5/pigment_replace/$tree$sfx
    j=$(PC_TREE=$tree PC_PATHWAY=$pathway PC_STEP=$step PC_SEARCH=$sname PC_SEARCH_START=${START[$sname]} PC_CTRL=$ctrl sbatch --parsable --export=ALL -p intel -c $cpus --mem=$mem -J pr_$tree$ctrl -D $d $PWD/curation_scripts/pigment_replace/replace.sbatch)
    echo "$tree ctrl=$ctrl job=$j cpus=$cpus $(date +%F_%T)" | tee -a results/step5/pigment_replace/jobs.txt
  done
done
