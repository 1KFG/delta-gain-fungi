#!/bin/bash
# source env.sh first (PC_* variables). Placement of all KS+KS_C domains, epa-ng with all placements.
sbatch --export=ALL,PC_EPA_ARGS="--filter-acc-lwr 0.999 --filter-max 10000" -D $PC_OUT -c 4 --mem=16G $PC_ROOT/slurm/step5_place_joint.sbatch
