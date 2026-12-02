#!/bin/bash
# Copy the stored alignment, tree, model and clade files of each step into results/step5/pigment_term_b/<group>/ (originals are not edited).
# Run from analysis/pathway_census. Steps that share one tree (same group) get one folder; clade files go to <group>/<step>/.
# NOTE: steps.tsv column source_at_run holds the worktree folders (DeltaGain_Fungi_wt_realdata, _wt_step5b) where the stored trees lived when this was run. They are a record, not portable. The copies this script made are committed in results/step5/pigment_term_b/<group>/; use those as the inputs for a re-run (term_b.py reads them, not source_at_run).
set -euo pipefail
O=$PWD/results/step5/pigment_term_b
tail -n +2 curation_scripts/pigment_term_b/steps.tsv | while IFS=$'\t' read -r g s src; do
  [ -d "$src" ] || { echo "source_at_run folder missing: $src (worktree removed). Inputs are already committed in results/step5/pigment_term_b/$g/" >&2; exit 1; }
  mkdir -p $O/$g/$s
  for f in ref_set.trim.afa ref.raxml.bestTree ref.raxml.bestModel; do cp -n $src/$f $O/$g/; done
  for f in clade_members.tsv clade_report.json; do cp -n $src/$f $O/$g/$s/; done
done
