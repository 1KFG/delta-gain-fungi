#!/bin/bash
# Copy the stored alignment, tree, model and clade files of each step into results/step5/pigment_term_b/<group>/ (originals are not edited).
# Run from analysis/pathway_census. Steps that share one tree (same group) get one folder; clade files go to <group>/<step>/.
set -euo pipefail
O=$PWD/results/step5/pigment_term_b
tail -n +2 curation_scripts/pigment_term_b/steps.tsv | while IFS=$'\t' read -r g s src; do
  mkdir -p $O/$g/$s
  for f in ref_set.trim.afa ref.raxml.bestTree ref.raxml.bestModel; do cp -n $src/$f $O/$g/; done
  for f in clade_members.tsv clade_report.json; do cp -n $src/$f $O/$g/$s/; done
done
