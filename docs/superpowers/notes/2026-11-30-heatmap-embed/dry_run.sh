#!/bin/bash
# Dry run of the three heatmap pairs on copies in $SCRATCH. The real REPORT.md files are not touched.
# For a real apply, the main session runs apply_report_text.py with --write on each REPORT.md (carotenoid: on the pigment branch).
set -uo pipefail
D=/bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi_wt_notes/docs/superpowers/notes
W="$(mktemp -d "${SCRATCH:?SCRATCH is not set}/heatmap_dry.XXXXXX")"
for r in melanin mycosporine carotenoid; do
  T=$(/usr/bin/python3.12 -c "import json;print(json.load(open('$D/2026-11-30-heatmap-embed/heatmap_embed.$r.pairs.json'))['meta']['target_default'])")
  cp "$T" "$W/$r.REPORT.md"
  echo "=== $r (copy of $T)"
  /usr/bin/python3.12 $D/2026-11-30-apply-report-text/apply_report_text.py --pairs $D/2026-11-30-heatmap-embed/heatmap_embed.$r.pairs.json --target "$W/$r.REPORT.md" --write --no-backup | grep -v '^[+-]' | head -20
  echo "exit: ${PIPESTATUS[0]}"
  # links to figures/out files must resolve from the report folder
  RD=$(dirname "$T")
  for f in $(grep -o 'figures/out/[A-Za-z0-9_.-]*\.\(png\|pdf\)' "$W/$r.REPORT.md" | sort -u); do [ -e "$RD/$f" ] || echo "MISSING link target: $RD/$f"; done
  echo "link check done"
done
echo "copies in $W"
