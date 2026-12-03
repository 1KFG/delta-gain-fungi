#!/usr/bin/bash -l
#SBATCH -p short -N 1 -n 1 -c 8 --mem 24gb --time 2:00:00
#SBATCH --out /bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi/analysis/terpene_evolution/cug_full/logs/bundle_%A_%a.log
# Full code-12 run: one array task = one bundle of about 15 genomes (about 1 h), run one after another.
# Each genome goes through scripts/run_cug_pilot.sbatch (same flags as the pilot: no --cb-general,
# transl_table=12 on the CDS lines). A failed genome is logged and the bundle continues.
# Submit: cd analysis/terpene_evolution && sbatch --array=0-<N-1>%20 scripts/run_cug_bundle.sbatch
#   N = number of bundles in cug_full/bundles.tsv.
# Outputs: cug_full/results/ (one set of extractor files per genome, timings.tsv); failures in cug_full/failed.tsv.
set -uo pipefail
HERE=/bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi/analysis/terpene_evolution
M=$HERE/cug_full/manifest.tsv
B=${SLURM_ARRAY_TASK_ID:?array task id}
export TRANSL_TABLE=12 NO_CBG=1 BGC_OUT=$HERE/cug_full/results
mkdir -p "$BGC_OUT" "$HERE/cug_full/logs"
awk -F'\t' -v b="$B" '$1==b {print $2"\t"$3}' "$M" | while IFS=$'\t' read -r ID NAME; do
  echo "== bundle $B genome $ID ($NAME) start $(date +%T)"
  if bash -l "$HERE/scripts/run_cug_pilot.sbatch" "$NAME" "$ID"; then
    echo "== $ID ok $(date +%T)"
  else
    echo "== $ID FAILED $(date +%T)"
    printf '%s\t%s\tbundle_%s\n' "$ID" "$NAME" "$B" >> "$HERE/cug_full/failed.tsv"
  fi
done
