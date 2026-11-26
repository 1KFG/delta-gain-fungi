#!/bin/bash
#SBATCH -p short
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=02:00:00
#SBATCH --job-name=pc_wrap
#SBATCH --output=pc_wrap_%j.log
# Runs one unchanged sbatch script of this folder with its temporary files on the node-local $SCRATCH.
# The Python tools use tempfile, which reads TMPDIR. This wrapper only sets TMPDIR and calls the script.
# No BASH_SOURCE; paths from the environment.
# Required env: PC_ROOT, PC_SBATCH (file name in $PC_ROOT/slurm, for example score_refs_decoys.sbatch),
# plus the variables that script needs.
set -euo pipefail
: "${PC_ROOT:?}" "${PC_SBATCH:?}" "${SCRATCH:?}"
export TMPDIR="$SCRATCH"
bash "$PC_ROOT/slurm/$PC_SBATCH"
