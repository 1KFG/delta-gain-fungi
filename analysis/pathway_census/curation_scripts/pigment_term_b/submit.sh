#!/bin/bash
# usage: submit.sh <group> <seconds per replicate (measured or estimated)>. Run from analysis/pathway_census. 100 replicates in tasks of about 1 h (1 CPU each).
set -euo pipefail
export PC_ROOT=$PWD
G=$1; S=$2
read -r NT RPT < <(python3 - "$S" <<'PY'
import sys
s=float(sys.argv[1])
ok=[1,2,4,5,10,20,25,50,100]  # tasks; replicates per task = 100/tasks
best=next((t for t in ok if 100/t*s<=3600), 100)
print(best, 100//best)
PY
)
echo "$G tasks=$NT reps_per_task=$RPT est_s_per_rep=$S"
PC_GROUP=$G PC_BS_PER_TASK=$RPT PC_BS_SEED_BASE=4000 sbatch --parsable --export=ALL -p intel -J tb_$G --array=1-$NT%8 -D $PWD curation_scripts/pigment_term_b/bs.sbatch
