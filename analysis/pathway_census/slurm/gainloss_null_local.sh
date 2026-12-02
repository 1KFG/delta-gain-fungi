#!/bin/bash
# Local run (inside a session job, 1 CPU per task) of one task of the prevalence-matched null; same R call as slurm/gainloss_null_models.sbatch.
# Used because SLURM jobs stayed pending (AssocGrpCpuLimit). Usage: gainloss_null_local.sh <set dir name> <task>
# Required env: PC_ROOT (analysis/pathway_census). Optional env: FORCE_ER (comma list of steps simulated under ER), NREP (default 500).
set -euo pipefail
module unload R 2>/dev/null || true
module load R/4.2.0 2>/dev/null
G="${PC_ROOT:?}/results/gainloss"
Rscript "$PC_ROOT/bin/run_null_sim_models.R" --primary "$G/$1" --outdir "$G/$1_null" --nrep "${NREP:-500}" --task "$2" --root stationary \
  --match_tol 0.1 ${FORCE_ER:+--force_er "$FORCE_ER"} > "$G/$1_null/gl_null_local_$2.log" 2>&1
