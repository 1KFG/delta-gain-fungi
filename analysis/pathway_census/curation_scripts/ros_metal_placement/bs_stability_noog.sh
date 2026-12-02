#!/bin/bash
# Clade-rule stability over the existing 20 standard bootstrap trees WITHOUT outgroups (outgroup leaves unlabelled). Same arguments as bs_stability.sh.
T=$1; J=$2; REFS=$3; STEPDEC=$4
R=$PWD/results/step5/ros_metal; I=$R/inputs_$T; O=$R/$J
/usr/bin/python3.12 bin/step5_bootstrap.py stability --best-tree $O/ref.raxml.bestTree --refs $REFS --decoys $I/decoys_all.faa \
  --members-fa $I/named_members.faa --decoy-scope per-step --step-decoys $STEPDEC --out-tsv $O/bootstrap/stability_noog.tsv \
  --out-json $O/bootstrap/stability_noog.json --bs-trees $O/bootstrap/all.bootstraps > /dev/null
grep -v heptaketide $O/bootstrap/stability_noog.tsv
