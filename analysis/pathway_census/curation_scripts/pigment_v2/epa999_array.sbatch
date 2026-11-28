#!/bin/bash
# Array wrapper: line N of PC_LIST (name, pathway, step, nq, src) -> epa999.sbatch logic. Env: PC_ROOT PC_LIST PC_RES (results folder)
#SBATCH -p intel
#SBATCH -c 4
#SBATCH --mem=8G
#SBATCH -t 4:00:00
#SBATCH -o epa999_arr_%A_%a.out
set -euo pipefail
: "${PC_ROOT:?}" "${PC_LIST:?}" "${PC_RES:?}"
IFS=$'\t' read -r name pw step nq src < <(sed -n "${SLURM_ARRAY_TASK_ID}p" $PC_LIST)
export PC_SRC=${src%/} PC_OUT=$PC_RES/$pw/$name PC_PATHWAY=$pw PC_STEP=$step
exec bash $PC_ROOT/curation_scripts/pigment_v2/epa999.sbatch
