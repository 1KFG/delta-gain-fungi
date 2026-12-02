#!/bin/bash
# Dry run on a copy in $SCRATCH: captions pairs first, then the heatmap embed pairs on the result. The real REPORT.md is not touched.
set -uo pipefail
N=/bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi_wt_notes/docs/superpowers/notes
R=/bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi_wt_pigment/analysis/pathway_census/reports/carotenoid
W="$(mktemp -d "${SCRATCH:?SCRATCH is not set}/car_captions_dry.XXXXXX")"
cp $R/REPORT.md $W/REPORT.orig.md; cp $R/REPORT.md $W/REPORT.md
E=$N/2026-11-30-apply-report-text/apply_report_text.py
echo "=== step 1: captions"; /usr/bin/python3.12 $E --pairs $N/2026-11-30-carotenoid-captions/carotenoid.captions.pairs.json --target $W/REPORT.md --write --no-backup > $W/step1.out 2>&1; echo "exit: $?"
cp $W/REPORT.md $W/REPORT.after1.md
echo "=== step 2: heatmap embed"; /usr/bin/python3.12 $E --pairs $N/2026-11-30-heatmap-embed/heatmap_embed.carotenoid.pairs.json --target $W/REPORT.md --write --no-backup > $W/step2.out 2>&1; echo "exit: $?"
for s in step1 step2; do echo "--- $s (non-diff lines)"; grep -v '^[+-]' $W/$s.out | cut -c1-200; done
echo "--- diff stats"; diff -U0 $W/REPORT.orig.md $W/REPORT.after1.md | grep -c '^@@'; diff $W/REPORT.orig.md $W/REPORT.md | grep -c '^<'; diff $W/REPORT.orig.md $W/REPORT.md | grep -c '^>'
wc -l $W/REPORT.orig.md $W/REPORT.after1.md $W/REPORT.md
RD=$R; for f in $(grep -o 'figures/out/[A-Za-z0-9_.-]*\.\(png\|pdf\)' $W/REPORT.md | sort -u); do [ -e "$RD/$f" ] || echo "MISSING link target: $f"; done; echo "link check done"
echo "copies in $W"
