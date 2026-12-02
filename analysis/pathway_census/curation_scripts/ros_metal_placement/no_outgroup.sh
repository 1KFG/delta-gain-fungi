#!/bin/bash
# Owner decision 2026-11-27: NO outgroups. Re-run the clade rule on the existing tree with the outgroup leaves left in the tree as UNLABELLED leaves
# (they are not removed from the alignment or the tree; no new tree), re-assign the saved epa-ng placements, and write per-step counts.
# From analysis/pathway_census: no_outgroup.sh <tree_id> <joint_id> "<STEP=ref.faa ...>" "<STEP=decoy.faa ...>" "<step step ...>"
T=$1; J=$2; REFS=$3; STEPDEC=$4; STEPS=$5
R=$PWD/results/step5/ros_metal; I=$R/inputs_$T; O=$R/$J; V=$O/no_outgroup; mkdir -p $V
module load zstd 2>/dev/null
UPO=$PWD/../enzymes_UPO/upo_place/bin/upo_place.py
cp $O/rep_ids.txt $V/rep_ids.txt; grep '>' $I/outgroups.faa | sed 's/>//' | cut -d' ' -f1 >> $V/rep_ids.txt
/usr/bin/python3.12 bin/step5_joint.py clades --decoy-scope per-step --step-decoys $STEPDEC --tree $O/ref.raxml.bestTree --refs $REFS \
  --decoys $I/decoys_all.faa ${NAMED:+--members-fa $I/named_members.faa} --reps $V/rep_ids.txt --joint-id ${J}_noog --out-dir $V > $V/clades.out 2>&1
zstd -dc -f $O/epa_result.jplace.gz -o $SCRATCH/${J}.jplace 2>/dev/null || gzip -dc $O/epa_result.jplace.gz > $SCRATCH/${J}.jplace
for S in $STEPS; do
  [ -s $V/clade_members.$S.tsv ] || { echo "no clade for $S" >> $V/skipped.txt; continue; }
  /usr/bin/python3.12 $UPO assign $SCRATCH/${J}.jplace --clades $V/clade_members.$S.tsv --min-lwr 0.5 --max-pendant 1.0 --out $V/assign.$S.tsv > /dev/null
done
rm -f $SCRATCH/${J}.jplace
