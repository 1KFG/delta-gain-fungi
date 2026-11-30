#!/bin/bash
# Apply the melanin report text pairs, including the regeneration of the generated blocks.
# Usage: apply_melanin.sh [--write] [TARGET_REPORT.md]
# Default target: wt_melanin reports/melanin/REPORT.md (branch pathway-census-melanin-myco).
# Order: (1) copy the report to $SCRATCH, (2) regenerate the <!-- BEGIN/END --> blocks on the copy with
# make_report_tables.py (tables_relabel), (3) apply the manual pairs on the copy (all assertions),
# (4) only with --write and only if (3) passed: write a backup next to the real report and copy the result over it.
# Dry run (default) never touches the real report. Absolute paths only (no BASH_SOURCE).
set -euo pipefail
D=/bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi_wt_notes/docs/superpowers/notes/2026-11-30-apply-report-text
WRITE=0
T=/bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi_wt_melanin/analysis/pathway_census/reports/melanin/REPORT.md
for a in "$@"; do
  case "$a" in
    --write) WRITE=1 ;;
    *) T="$a" ;;
  esac
done
# analysis/pathway_census of the worktree that holds the report; set PATHWAY_CENSUS when TARGET is a copy elsewhere
PC="${PATHWAY_CENSUS:-$(cd "$(dirname "$T")/../.." && pwd)}"
M="$PC/results"
W="$(mktemp -d "${SCRATCH:?SCRATCH is not set}/apply_melanin.XXXXXX")"
cp "$T" "$W/REPORT.md"
cp "$T" "$W/REPORT.orig.md"
echo "== step 1: regenerate the generated blocks on a scratch copy ($W/REPORT.md)"
( cd "$PC" && /usr/bin/python3.12 -B reports/melanin/bin/make_report_tables.py --report "$W/REPORT.md" --tables reports/melanin/tables_relabel \
  --pathways pathways --min-scores "$M/step3/melanin_myco/min_scores.combined.omt100.6.PROVISIONAL.tsv" \
  --search-summary "$M/search/melanin_myco_full/summary.txt" --summary-v1 "$M/step5/other_steps_summary.tsv" \
  --summary-v2 "$M/step5/other_steps_summary.v2.tsv" --summary-allplace "$M/step5/other_steps_summary.allplace.tsv" \
  --pks-calls "$M/step5/melanin_dhn/pks_joint_id0.8/joint_report/calls_per_step.tsv" )
echo "== step 2: apply the manual pairs on the scratch copy (assertions; the real report is not touched yet)"
set +e
/usr/bin/python3.12 "$D/apply_report_text.py" --pairs "$D/melanin.pairs.json" --target "$W/REPORT.md" --write --no-backup
RC=$?
set -e
if [ "$RC" = 2 ]; then echo "assertion failed: real report not touched"; exit 2; fi
echo "== total change real report -> final: $(diff "$T" "$W/REPORT.md" | grep -c '^[<>]') changed lines (diff <,>)"
if [ "$WRITE" = 1 ]; then
  BAK="$T.bak-$(date +%Y%m%d-%H%M%S)"
  cp "$T" "$BAK"; cp "$W/REPORT.md" "$T"
  echo "backup: $BAK ; written: $T"
else
  echo "dry run: real report not written (use --write). Final text for inspection: $W/REPORT.md"
fi
exit $RC
