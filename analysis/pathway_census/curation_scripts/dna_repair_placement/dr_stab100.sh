#!/bin/bash
# For one tree: join the 50 replicates (bootstrap_nni, seeds 1001-1010) and 50 more (bootstrap_nni_b2, seeds 2001-2010) into bootstrap_nni100,
# then run raxml-ng --support (FBP, TBE) and the clade-rule stability. Rule unchanged. Run from analysis/pathway_census: dr_stab100.sh <tree>
# Needs env: nothing else. No BASH_SOURCE.
set -euo pipefail
T=$1
R=$PWD/results/step5/dna_repair_v3; O=$R/$T; I=$R/inputs_$T; B=$O/bootstrap_nni100
export PATH="$HOME/.pixi/bin:$PATH"
mkdir -p $B
cat $O/bootstrap_nni/bs_*.raxml.bootstraps $O/bootstrap_nni_b2/bs_*.raxml.bootstraps > $B/all.bootstraps
echo "$T bootstrap trees: $(wc -l < $B/all.bootstraps)"
pixi exec -c conda-forge -c bioconda -s raxml-ng==2.0.4 -- raxml-ng --support --tree $O/ref.raxml.bestTree --bs-trees $B/all.bootstraps --bs-metric fbp,tbe \
  --prefix $O/support_bootstrap_nni100 --threads 2 --redo > $O/support_bootstrap_nni100.stdout 2>&1
REFARGS=""; for f in $I/refs_*.faa; do b=$(basename $f .faa); [ "$b" = refs_all ] && continue; REFARGS="$REFARGS ${b#refs_}=$f"; done
/usr/bin/python3.12 bin/step5_bootstrap.py stability --best-tree $O/ref.raxml.bestTree --refs $REFARGS --decoys $I/decoys_all.faa \
  --decoy-scope union --out-tsv $B/stability.tsv --out-json $B/stability.json --bs-trees $B/all.bootstraps | tail -1
/usr/bin/python3.12 bin/step5_bootstrap.py support --best-tree $O/ref.raxml.bestTree --refs $REFARGS --decoys $I/decoys_all.faa --decoy-scope union \
  --fbp-tree $O/support_bootstrap_nni100.raxml.supportFBP --tbe-tree $O/support_bootstrap_nni100.raxml.supportTBE --out-tsv $B/support_nodes.tsv --out-json $B/support_nodes.json | tail -1
cat $B/stability.tsv
