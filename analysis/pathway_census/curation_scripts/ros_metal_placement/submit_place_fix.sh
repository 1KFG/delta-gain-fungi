#!/bin/bash
# Re-place on an existing tree with the fixed extraction. From analysis/pathway_census:
#   submit_place_fix.sh <fix folder name> <joint_id> "<step ...>" <scores file name> <cpus> [mem]
F=$1; J=$2; STEPS=$3; SCORES=$4; CPUS=${5:-8}; MEM=${6:-16G}
R=$PWD/results/step5/ros_metal
export PC_ROOT=$PWD PC_STEP=$J PC_PATHWAY=$J PC_PATHWAY_YAML=$R/joint_pathways/$J.yaml PC_CAND_DIR=$PWD/results/search/${J}_union \
  PC_STEP_CAND_DIR=$PWD/results/search/$J PC_STEPS="$STEPS" PC_MIN_SUPPORT=0.5 PC_SCORES=$PWD/results/search/$J/$SCORES \
  PC_GENOMES=$PWD/results/manifests/genomes.corrected.tsv.zst PC_OUT=$R/$F PC_EPA_ARGS='--filter-acc-lwr 0.999 --filter-max 10000'
sbatch --parsable --export=ALL -p intel -c $CPUS --mem=$MEM -J place_$F -D $R/$F $PC_ROOT/slurm/step5_place_joint.sbatch
