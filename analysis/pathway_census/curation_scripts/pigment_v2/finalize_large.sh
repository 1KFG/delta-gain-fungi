#!/bin/bash
# Collect the tables of the larger-tree test (2026-11-28). Run from analysis/pathway_census after all jobs end.
# Placement comparisons use epa_compare.py: "before" = the tree named, "after" = the larger tree. Boundary files: boundary.py large vs old, large vs rebuilt50.
set -euo pipefail
R=results/step5/pigment_v2; L=results/step5/pigment_v2_large; PR=results/step5/pigment_replace; PY=/usr/bin/python3.12; C=curation_scripts/pigment_v2; S=$L/stab
mkdir -p $S
for t in ggpp_synthase omt_v2; do
  case $t in ggpp_synthase) pw=carotenoid; st=ggpp_synthase;; omt_v2) pw=mycosporine; st=omt;; esac
  nq=$(grep -c '>' $R/$t/domains.faa)
  for k in old rebuilt50; do
    case $k in old) src=$PWD/$R/$t/oldtree; o=$PR/$t;; rebuilt50) src=$PWD/$R/$t/newtree_place; o=$R/$t/newtree;; esac
    rm -rf $L/cmp_${k}_$t; mkdir -p $L/cmp_${k}_$t/$pw; ln -s $PWD/$L/$t/newtree_place $L/cmp_${k}_$t/$pw/$t
    printf "$t\t$pw\t$st\t$nq\t$src\n" > $L/lst_${k}_$t.tsv
    $PY $C/epa_compare.py $L/lst_${k}_$t.tsv $L/cmp_${k}_$t prefix_aliases.tsv $S/placement_large_vs_${k}_$t.tsv $S/transitions_large_vs_${k}_$t.tsv
    $PY $C/boundary.py $o/clade_members.tsv $L/$t/newtree/clade_members.tsv $o/clade_report.json $L/$t/newtree/clade_report.json > $S/boundary_large_vs_${k}_$t.json
  done
  bash $C/run_stability_large.sh $t $L/$t/newtree $S/large_$t
done
echo finalize_large done
