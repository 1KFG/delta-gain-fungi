#!/bin/bash
# Stability + rogue-leaf diagnostic for one tree folder. usage: run_stability_large.sh <ggpp_synthase|omt_v2> <tree folder with ref.raxml.bestTree and bootstrap_nni/> <out prefix>. Run from analysis/pathway_census.
set -euo pipefail
B=/bigdata/stajichlab/shared/projects/BFD
case $1 in
 ggpp_synthase) I=$B/DeltaGain_Fungi_wt_realdata/analysis/pathway_census/results/step5/carotenoid/ggpp_synthase/inputs; ARGS="--rule v1 --refs refs/carotenoid/ggpp_synthase.faa --decoys $I/decoys_in_tree.faa --members-fa $I/members_in_tree.faa" ;;
 omt_v2) I=$B/DeltaGain_Fungi_wt_step5b/analysis/pathway_census/results/step5/other_inputs/tree_inputs/omt_v2; ARGS="--rule multi --refs $I/refs.faa --decoys $I/decoys.faa --members-fa $I/members.faa --outgroup $I/outgroups.faa" ;;
esac
D=$2
cat $D/bootstrap_nni/bs_*.raxml.bootstraps > $D/bootstrap_nni/all.bootstraps
/usr/bin/python3.12 curation_scripts/pigment_v2/stability_rogue.py $ARGS --best $D/ref.raxml.bestTree --bs $D/bootstrap_nni/all.bootstraps --out-prefix $3 --ks 5,10,20,40,80 > $3.print
