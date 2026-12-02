#!/bin/bash
# Rerun the clade-rule stability (bootstrap trees unchanged) in dna_repair_v2 for every tree. From analysis/pathway_census.
R=$PWD/results/step5/dna_repair_v2
for T in $(tail -n +2 $PWD/curation_scripts/dna_repair_placement/trees.tsv | cut -f1); do
  O=$R/$T; I=$R/inputs_$T; REFARGS=""
  for f in $I/refs_*.faa; do b=$(basename $f .faa); [ "$b" = refs_all ] && continue; REFARGS="$REFARGS ${b#refs_}=$f"; done
  /usr/bin/python3.12 $PWD/bin/step5_bootstrap.py stability --best-tree $O/ref.raxml.bestTree --refs $REFARGS --decoys $I/decoys_all.faa --decoy-scope union \
    --out-tsv $O/bootstrap_nni/stability.tsv --out-json $O/bootstrap_nni/stability.json --bs-trees $O/bootstrap_nni/all.bootstraps > /dev/null && echo "$T ok"
done
