#!/bin/bash
# Apply the mycosporine report text pairs. Default: dry run (no file written).
# Usage: apply_mycosporine.sh [--write] [TARGET_REPORT.md]
# Default target: /bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi_wt_melanin/analysis/pathway_census/reports/mycosporine/REPORT.md
# Absolute paths only (no BASH_SOURCE).
set -euo pipefail
D=/bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi_wt_notes/docs/superpowers/notes/2026-11-30-apply-report-text
WRITE=""
T="/bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi_wt_melanin/analysis/pathway_census/reports/mycosporine/REPORT.md"
for a in "$@"; do
  case "$a" in
    --write) WRITE="--write" ;;
    *) T="$a" ;;
  esac
done
exec /usr/bin/python3.12 "$D/apply_report_text.py" --pairs "$D/mycosporine.pairs.json" --target "$T" $WRITE
