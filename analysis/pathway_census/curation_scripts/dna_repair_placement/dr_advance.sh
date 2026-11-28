#!/bin/bash
# Idempotent: for every tree whose prepare job finished, submit place and bootstrap (once); when the bootstrap array has finished, submit stab (once).
# Markers: results/step5/dna_repair/<tree>/.place_job .boot_job .stab_job. Run from analysis/pathway_census.
D=$PWD/curation_scripts/dna_repair_placement; R=$PWD/results/step5/${DR_RESDIR:-dna_repair}
for T in $(tail -n +2 ${DR_TREES:-$D/trees.tsv} | cut -f1); do
  O=$R/$T
  [ -s $O/prepare_timing.txt ] && [ -s $O/clade_members.tsv ] || continue
  [ -e $O/.place_job ] || $D/dr_submit.sh place $T 8 16G > $O/.place_job
  [ -e $O/.boot_job ] || $D/dr_submit.sh boot $T 5 10 > $O/.boot_job
  if [ -e $O/.boot_job ] && [ ! -e $O/.stab_job ]; then
    J=$(cat $O/.boot_job)
    if [ -z "$(squeue -h -j $J 2>/dev/null)" ] && [ "$(ls $O/bootstrap_nni/bs_*.time 2>/dev/null | wc -l)" = 10 ]; then $D/dr_submit.sh stab $T > $O/.stab_job; echo "stab $T"; fi
  fi
done
