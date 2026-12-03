#!/bin/bash
# Placement for laccase_agaricomycotina after clades_split.sh (parallel hmmalign variant). Run from analysis/pathway_census. No BASH_SOURCE.
set -euo pipefail
export PC_ROOT=$PWD PC_PATHWAY=melanin_laccase PC_STEP=laccase_agaricomycotina PC_CAND_DIR=$PWD/results/search/melanin_laccase_full
export PC_OUT=$PWD/results/step5/melanin_laccase/laccase_agaricomycotina PC_MIN_SUPPORT=0.5 PC_EPA_ARGS="--filter-acc-lwr 0.999 --filter-max 10000"
export PC_MANIFEST=$PWD/results/manifests/chunk_manifest.size4000.tsv.zst PC_ALIASES=$PWD/results/manifests/prefix_aliases.6rows.tsv
j=$(sbatch --parsable --export=ALL -p intel -c 15 -D $PC_OUT slurm/step5_place_parallel.sbatch)
echo "place_parallel=$j $(date +%F_%T)" | tee -a $PC_OUT/jobs.txt
