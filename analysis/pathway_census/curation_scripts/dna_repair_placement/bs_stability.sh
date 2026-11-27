#!/bin/bash
# After the bootstrap array of one joint tree: support trees (raxml-ng --support, FBP and TBE) and the stability of the clade rule over the
# bootstrap trees. From analysis/pathway_census:  bs_stability.sh <tree_id> <joint_id> "<STEP=ref.faa ...>" "<STEP=decoy.faa ...>"
# Named leaves and outgroups are both passed as bounding leaves (--members-fa); the stability tool has no outgroup option.
T=$1; J=$2; REFS=$3; STEPDEC=$4
R=$PWD/results/step5/ros_metal; I=$R/inputs_$T; O=$R/$J
cat $I/named_members.faa $I/outgroups.faa > $I/members_plus_outgroups.faa
PC_OUT=$O SLURM_CPUS_PER_TASK=2 bash $PWD/slurm/step5_support_joint.sbatch | tail -1
/usr/bin/python3.12 bin/step5_bootstrap.py stability --best-tree $O/ref.raxml.bestTree --refs $REFS --decoys $I/decoys_all.faa \
  --members-fa $I/members_plus_outgroups.faa --decoy-scope per-step --step-decoys $STEPDEC --out-tsv $O/bootstrap/stability.tsv \
  --out-json $O/bootstrap/stability.json --bs-trees $O/bootstrap/all.bootstraps | tail -1
