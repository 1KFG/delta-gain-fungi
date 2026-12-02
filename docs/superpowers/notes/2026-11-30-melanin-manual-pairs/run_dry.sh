#!/bin/bash
# Dry run of the manual melanin pairs on a COPY of the report in $SCRATCH. Nothing in the worktree is written.
# Usage: run_dry.sh [TARGET_REPORT.md]      (default: wt_melanin reports/melanin/REPORT.md)
# Steps: (1) rebuild genome_calls.relabel.tsv in $SCRATCH (build_genome_calls.py + relabel_rules.py), (2) recount all numbers,
# (3) build melanin.manual.pairs.json from the copy, (4) engine dry run (every old string must occur once).
# Run order with the first apply pass: apply_melanin.sh (blocks + first pairs), then these pairs. Do NOT run make_report_tables.py
# afterwards unless the proposed generator patch (make_report_tables.generator_fix.diff) is applied.
# Absolute paths only (no BASH_SOURCE).
set -euo pipefail
N=/bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi_wt_notes/docs/superpowers/notes/2026-11-30-melanin-manual-pairs
E=/bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi_wt_notes/docs/superpowers/notes/2026-11-30-apply-report-text/apply_report_text.py
PC=/bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi_wt_melanin/analysis/pathway_census
S5=/bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi_wt_step5b/analysis/pathway_census/results
SP=/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/tables/species.parquet
T="${1:-$PC/reports/melanin/REPORT.md}"
W="$(mktemp -d "${SCRATCH:?SCRATCH is not set}/melanin_manual.XXXXXX")"
cp "$T" "$W/REPORT.md"
cd "$PC"
/usr/bin/python3.12 -B reports/melanin/bin/build_genome_calls.py --species-parquet "$SP" --steps reports/melanin/bin/steps.tsv \
  --root mel="$PC/results" --root s5b="$S5" --search-dir "$PC/results/search/melanin_myco_full" --prefix-aliases prefix_aliases.tsv --out "$W/genome_calls.tsv" > "$W/build.log"
/usr/bin/python3.12 -B reports/melanin/bin/relabel_rules.py --calls "$W/genome_calls.tsv" --out "$W/genome_calls.relabel.tsv"
/usr/bin/python3.12 -B "$N/recount_melanin_manual.py" --pc "$PC" --calls "$W/genome_calls.relabel.tsv" --out-dir "$W"
/usr/bin/python3.12 -B "$N/make_manual_pairs.py" --report "$W/REPORT.md" --numbers "$W/numbers.json" --out "$W/melanin.manual.pairs.json"
set +e
/usr/bin/python3.12 -B "$E" --pairs "$W/melanin.manual.pairs.json" --target "$W/REPORT.md" --full-diff
RC=$?
set -e
echo "engine exit code $RC (0 ok, 2 an old string did not occur once, 3 a stale phrase over its limit). Work folder: $W"
exit $RC
