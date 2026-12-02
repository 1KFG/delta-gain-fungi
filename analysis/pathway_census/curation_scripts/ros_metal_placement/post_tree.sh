#!/bin/bash
# After prepare of a rebuilt tree: place (SLURM) and NNI bootstrap (100 replicates: 25 tasks x 4, 1 CPU each).
# From analysis/pathway_census: post_tree.sh <folder> <joint_id> "<steps>" <scores file> <mem>
F=$1; J=$2; STEPS=$3; SC=$4; MEM=${5:-16G}
R=$PWD/results/step5/ros_metal
curation_scripts/ros_metal_placement/submit_place_fix.sh $F $J "$STEPS" $SC 8 $MEM
PC_OUT=$R/$F PC_BS_PER_TASK=4 PC_BS_DIR=bootstrap_nni PC_BS_EXTRA="--opt-topology nni" sbatch --parsable --export=ALL -p intel -c 1 --mem=3072M --array=1-25 -J bsnni_$F -D $R/$F slurm/step5_bootstrap_joint.sbatch
