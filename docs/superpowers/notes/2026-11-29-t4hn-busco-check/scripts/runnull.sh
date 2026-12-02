#!/bin/bash
# usage: runnull.sh <variant dir> <tol>   (4 tasks in parallel, 500 reps each)
module unload R 2>/dev/null; module load R/4.2.0 2>/dev/null
V=$1; TOL=$2; ROOT=${3:-stationary}
for t in 1 2 3 4; do Rscript $PWD/bin/run_null_sim_models.R --primary $PWD/$V --outdir $PWD/${V}_null --nrep 500 --task $t --root $ROOT --match_tol $TOL > $V/null_${ROOT}_${TOL}_$t.log 2>&1 & done
wait; echo done $V $TOL
