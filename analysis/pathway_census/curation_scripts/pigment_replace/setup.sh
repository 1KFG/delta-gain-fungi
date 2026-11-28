#!/bin/bash
# Set up the re-placement folders (2026-11-27). Run from analysis/pathway_census. Reads the source worktrees; writes only under results/.
# Per tree: results/step5/pigment_replace/<tree>/ (fixed extraction + new placement) and <tree>_ctrl/ (old domains, new epa-ng settings).
set -euo pipefail
R=$PWD/results/step5/pigment_replace
tail -n +2 curation_scripts/pigment_replace/trees.tsv | while IFS=$'\t' read -r tree pathway step src sname ssrc cpus mem; do
  # search tables (candidates, searched manifests): copies
  S=$PWD/results/search/$sname; mkdir -p $S
  for f in $ssrc/candidates.chunk*.PROVISIONAL.tsv.zst $ssrc/searched.chunk*.tsv; do [ -e $S/$(basename $f) ] || cp $f $S/; done
  for d in $tree ${tree}_ctrl; do
    O=$R/$d; mkdir -p $O/old
    for f in ref_set.faa ref_set.trim.afa ref.raxml.bestTree ref.raxml.bestModel clade_members.tsv clade_report.json rep_ids.txt clusters.tsv.zst; do cp $src/$f $O/; done
    for f in domains.faa domain_coords.tsv extract_failures.tsv extract_summary.json assign.tsv placements.tsv assigned.PROVISIONAL.tsv candidates_step.tsv SUMMARY.tsv; do cp $src/$f $O/old/; done
  done
  cp $src/domains.faa $R/${tree}_ctrl/domains.faa
done
