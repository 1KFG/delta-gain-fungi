#!/bin/bash
# Step 4 search for melanin_laccase: 6 chunks of the size-4000 manifest. Run from analysis/pathway_census after step2.sbatch. No BASH_SOURCE.
set -euo pipefail
export PC_ROOT=$PWD PC_PATHWAY=$PWD/pathways/melanin_laccase.yaml PC_HMM_DIR=$PWD/results/hmms/melanin_laccase \
  PC_CHUNKS=$PWD/results/manifests/chunk_manifest.size4000.tsv.zst PC_MIN_SCORES=$PWD/results/step2/melanin_laccase/min_scores.PROVISIONAL.tsv \
  PC_OUT_DIR=$PWD/results/search/melanin_laccase_full PC_PROVISIONAL=1
mkdir -p $PC_OUT_DIR; cd $PC_OUT_DIR
for i in 0 1 2 3 4 5; do PC_CHUNK_ID=$i sbatch --parsable --export=ALL -p intel -c 16 --mem=32G --time=04:00:00 --job-name=lac_s4_$i $PC_ROOT/slurm/search_chunk.sbatch; done | tee submit.txt
