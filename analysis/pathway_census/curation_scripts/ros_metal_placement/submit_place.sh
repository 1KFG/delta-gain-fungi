#!/bin/bash
# Submit (or run locally) slurm/step5_place_joint.sbatch for one joint tree. From analysis/pathway_census:
#   submit_place.sh <tree_id> <joint_id> "<step step ...>" "<pathway/step ...>" <scores file name> <cpus> [local|dependency job id]
T=$1; J=$2; STEPS=$3; PWSTEPS=$4; SCORES=$5; CPUS=${6:-4}; MODE=${7:-}
R=$PWD/results/step5/ros_metal; O=$R/$J
/usr/bin/python3.12 curation_scripts/ros_metal_placement/make_joint_pathway.py $R/joint_pathways/$J.yaml $J $PWSTEPS
export PC_ROOT=$PWD PC_STEP=$J PC_PATHWAY=$J PC_PATHWAY_YAML=$R/joint_pathways/$J.yaml PC_CAND_DIR=$PWD/results/search/${J}_union \
  PC_STEP_CAND_DIR=$PWD/results/search/$J PC_STEPS="$STEPS" PC_MIN_SUPPORT=0.5 PC_SCORES=$PWD/results/search/$J/$SCORES \
  PC_GENOMES=$PWD/results/manifests/genomes.corrected.tsv.zst PC_OUT=$O PC_EPA_ARGS='--filter-acc-lwr 0.999 --filter-max 10000'
if [ "$MODE" = local ]; then
  cd $O && SLURM_CPUS_PER_TASK=$CPUS nohup bash $PC_ROOT/slurm/step5_place_joint.sbatch > $O/local_place.out 2>&1 &
  echo "local pid $!"
else
  sbatch --parsable --export=ALL -p intel -c $CPUS --mem=${PC_MEM:-16G} ${MODE:+--dependency=afterok:$MODE} -D $O $PC_ROOT/slurm/step5_place_joint.sbatch
fi
