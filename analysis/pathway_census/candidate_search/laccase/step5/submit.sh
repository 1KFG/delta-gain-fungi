#!/bin/bash
# Submit step 5 for laccase_agaricomycotina: prepare -> multi_ref_clades -> place (afterok chain). Run from analysis/pathway_census after inputs.sbatch.
set -euo pipefail
T=$PWD/results/step5/laccase_inputs/tree
export PC_ROOT=$PWD PC_PATHWAY=melanin_laccase PC_STEP=laccase_agaricomycotina PC_CAND_DIR=$PWD/results/search/melanin_laccase_full
export PC_OUT=$PWD/results/step5/melanin_laccase/laccase_agaricomycotina PC_DECOYS_FA=$T/decoys.faa PC_MEMBERS_FA=$T/members.faa PC_OUTGROUP_FA=$T/outgroups.faa PC_OUTGROUP_ROLE=tree_outgroup
export PC_RAXML_THREADS=4 PC_RAXML_STARTS='pars{2}' PC_MIN_SUPPORT=0.5 PC_MAX_REPS=300
export PC_MANIFEST=$PWD/results/manifests/chunk_manifest.size4000.tsv.zst PC_ALIASES=$PWD/results/manifests/prefix_aliases.6rows.tsv
export PC_EPA_ARGS="--filter-acc-lwr 0.999 --filter-max 10000"
mkdir -p $PC_OUT
SB="sbatch --parsable --export=ALL -p intel -c 15 -D $PC_OUT"
j1=$($SB $PWD/candidate_search/laccase/step5/prepare.sbatch)
j2=$(sbatch --parsable --export=ALL -p intel -D $PC_OUT --dependency=afterok:$j1 slurm/step5_multi_ref_clades.sbatch)
j3=$($SB --dependency=afterok:$j2 slurm/step5_place.sbatch)
echo "prepare=$j1 clades=$j2 place=$j3 $(date +%F_%T)" | tee -a $PC_OUT/jobs.txt
