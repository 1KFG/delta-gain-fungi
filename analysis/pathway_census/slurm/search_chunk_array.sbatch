#!/bin/bash
#SBATCH -p intel
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=04:00:00
#SBATCH --job-name=pc_rm
#SBATCH --output=pc_chunk_%A_%a.log
# Array wrapper around slurm/search_chunk.sbatch: chunk id = SLURM_ARRAY_TASK_ID.
# Submit with a throttle, e.g. sbatch --array=0-11%6. No BASH_SOURCE.
# Required env: PC_ROOT, PC_PATHWAY, PC_HMM_DIR, PC_CHUNKS, PC_MIN_SCORES, PC_OUT_DIR. Optional: PC_PROVISIONAL=1.
set -euo pipefail
: "${PC_ROOT:?}" "${PC_PATHWAY:?}" "${PC_HMM_DIR:?}" "${PC_CHUNKS:?}" "${PC_MIN_SCORES:?}" "${PC_OUT_DIR:?}"
: "${SCRATCH:?SCRATCH not set}" "${SLURM_ARRAY_TASK_ID:?}"
module load hmmer/3.4
EXTRA=""
if [ "${PC_PROVISIONAL:-0}" = "1" ]; then EXTRA="--provisional"; fi
/usr/bin/python3.12 "$PC_ROOT/bin/search_chunk.py" --pathway "$PC_PATHWAY" --hmm-dir "$PC_HMM_DIR" \
  --chunk-manifest "$PC_CHUNKS" --chunk-id "$SLURM_ARRAY_TASK_ID" --min-scores "$PC_MIN_SCORES" \
  --out-dir "$PC_OUT_DIR" --cpus "${SLURM_CPUS_PER_TASK:-16}" $EXTRA
