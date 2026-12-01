#!/bin/bash
# Support trees and clade-rule stability over the NNI bootstrap trees of a rebuilt tree (no outgroups).
# From analysis/pathway_census: stab_nni.sh <folder> <inputs name> "<STEP=ref.faa ...>" "<STEP=decoy.faa ...>"
F=$1; T=$2; REFS=$3; STEPDEC=$4
R=$PWD/results/step5/ros_metal; I=$R/inputs_$T; O=$R/$F
PC_OUT=$O PC_BS_DIR=bootstrap_nni SLURM_CPUS_PER_TASK=4 bash $PWD/slurm/step5_support_joint.sbatch > /dev/null
/usr/bin/python3.12 bin/step5_bootstrap.py stability --best-tree $O/ref.raxml.bestTree --refs $REFS --decoys $I/decoys_all.faa \
  --members-fa $I/named_members.faa --decoy-scope per-step --step-decoys $STEPDEC --out-tsv $O/bootstrap_nni/stability.tsv \
  --out-json $O/bootstrap_nni/stability.json --bs-trees $O/bootstrap_nni/all.bootstraps > /dev/null
grep -v hepta $O/bootstrap_nni/stability.tsv
