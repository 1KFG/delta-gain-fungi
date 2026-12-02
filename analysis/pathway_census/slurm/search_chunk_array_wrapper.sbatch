#!/bin/bash
#SBATCH -p short
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=02:00:00
#SBATCH --job-name=pc_chunk_arr
#SBATCH --output=pc_chunk_%A_%a.log
# Array form of slurm/search_chunk.sbatch: the array task id is the chunk id. It only sets PC_CHUNK_ID and runs
# the unchanged script. No BASH_SOURCE; paths from the environment.
# Required env: PC_ROOT, PC_PATHWAY, PC_HMM_DIR, PC_CHUNKS, PC_MIN_SCORES, PC_OUT_DIR. Optional: PC_PROVISIONAL=1.
# Submit with: sbatch --export=ALL --array=0-23%6 ... (the %6 keeps at most 6 chunks running at once).
set -euo pipefail
: "${PC_ROOT:?}" "${SLURM_ARRAY_TASK_ID:?}" "${SCRATCH:?}"
export PC_CHUNK_ID="$SLURM_ARRAY_TASK_ID"
export TMPDIR="$SCRATCH"
bash "$PC_ROOT/slurm/search_chunk.sbatch"
