#!/bin/bash
# Run term_b.py for the groups given as arguments (all steps of each group listed in steps.tsv). Run from analysis/pathway_census.
# steps.tsv column source_at_run is a record of the worktree folders used at run time; this script reads only group and step, and term_b.py reads results/step5/pigment_term_b/<group>/ (committed).
set -euo pipefail
for g in "$@"; do
  args=(); while IFS=$'\t' read -r gg s src; do [ "$gg" = "$g" ] && args+=(--step "$s"); done < <(tail -n +2 curation_scripts/pigment_term_b/steps.tsv)
  /usr/bin/python3.12 -I curation_scripts/pigment_term_b/term_b.py --root "$PWD" --group "$g" "${args[@]}" > /dev/null
  echo "$g done"
done
