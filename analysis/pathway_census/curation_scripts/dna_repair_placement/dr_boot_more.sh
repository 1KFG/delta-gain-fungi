#!/bin/bash
# Add 50 NNI bootstrap replicates (10 tasks of 5, seeds 2001-2010) to the 4 trees of the label-changing steps.
# Existing replicates (seeds 1001-1010, folder bootstrap_nni) are not changed. New folder: bootstrap_nni_b2. Run from analysis/pathway_census.
# No BASH_SOURCE: paths from $PWD.
R=$PWD/results/step5/dna_repair_v3
mkdir -p $PWD/logs_dr
for T in snf2 sf2hel chek mgmt_atl; do
  export PC_OUT=$R/$T PC_BS_PER_TASK=5 PC_BS_EXTRA='--opt-topology nni' PC_BS_DIR=bootstrap_nni_b2 PC_BS_SEED_BASE=2000
  j=$(sbatch --parsable --export=ALL -p intel -c 1 --mem=4G --array=1-10 -J dr_boot2_$T -D $PWD/logs_dr $PWD/slurm/step5_bootstrap_joint.sbatch)
  echo "$T $j"
done
