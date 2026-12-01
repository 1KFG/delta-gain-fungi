#!/bin/bash
#SBATCH -p short
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=01:00:00
#SBATCH --job-name=pc_tsam
#SBATCH --output=pc_tsam_%j.log
# Step 2 add-on: list every decoy and other-step reference at or above the rule min_score (bin/target_scores_at_min.py).
# No BASH_SOURCE; paths from the environment.
# Required env: PC_ROOT, PC_PATHWAY_ID, PC_OUT_DIR, PC_MIN_SCORES. Optional: PC_TAG.
set -euo pipefail
: "${PC_ROOT:?}" "${PC_PATHWAY_ID:?}" "${PC_OUT_DIR:?}" "${PC_MIN_SCORES:?}"
module load hmmer/3.4
/usr/bin/python3.12 "$PC_ROOT/bin/target_scores_at_min.py" \
  --refs-dir "$PC_ROOT/refs/$PC_PATHWAY_ID" \
  --hmm-dir "$PC_ROOT/results/hmms/$PC_PATHWAY_ID" \
  --min-scores "$PC_MIN_SCORES" \
  --out "$PC_OUT_DIR/target_scores_at_min${PC_TAG:+.$PC_TAG}.tsv" --tag "${PC_TAG:-}" --cpus "${SLURM_CPUS_PER_TASK:-2}"
