#!/bin/bash
# Copy the candidate folders and pks_scores.tsv without the proteins that have no KS hit (they cannot be cut or placed on the KS tree).
set -euo pipefail
: "${PC_ROOT:?}"
D=$PC_ROOT/results/step5/melanin_dhn/pks_ks; X=$D/nokshit_ids.txt
tail -n +2 $D/ks_coords.tsv.fail | cut -f1 > $X
for sub in pks_joint pks_joint_union; do
  mkdir -p $D/cand/$sub
  for f in $PC_ROOT/results/search/$sub/candidates.chunk*.PROVISIONAL.tsv.zst; do
    zstd -dc $f | awk -F'\t' 'NR==FNR{x[$1]=1; next} /^#/ || !($1 in x)' $X - | zstd -q -T0 -o $D/cand/$sub/$(basename $f) -f
  done
done
awk -F'\t' 'NR==FNR{x[$1]=1; next} !($1 in x)' $X $PC_ROOT/results/search/pks_joint/pks_scores.tsv > $D/cand/pks_scores.tsv
wc -l $X $D/cand/pks_scores.tsv $PC_ROOT/results/search/pks_joint/pks_scores.tsv
