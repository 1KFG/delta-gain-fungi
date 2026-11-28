#!/bin/bash
# Collect the tables of the pigment v2 run (2026-11-28). Run from analysis/pathway_census after all jobs end.
set -euo pipefail
R=results/step5/pigment_v2; PR=results/step5/pigment_replace; PY=/usr/bin/python3.12; C=curation_scripts/pigment_v2
TR="ggpp_synthase:carotenoid:ggpp_synthase ddgs:mycosporine:ddgs omt_v2:mycosporine:omt astaxanthin_synthase:carotenoid:astaxanthin_synthase hppd_v2:melanin_ldopa:hppd tyrosinase_v2:melanin_ldopa:tyrosinase ayg1:melanin_dhn:ayg1"
for k in A B C D; do rm -rf $R/cmp$k; mkdir -p $R/cmp$k/carotenoid $R/cmp$k/melanin_dhn $R/cmp$k/melanin_ldopa $R/cmp$k/mycosporine; done
: > $R/lstA.tsv; : > $R/lstB.tsv; : > $R/lstC.tsv; : > $R/lstD.tsv
for x in $TR; do IFS=: read t pw st <<< "$x"; nq=$(grep -c '>' $R/$t/domains.faa)
  ln -s $PWD/$R/$t/oldtree $R/cmpA/$pw/$t; printf "$t\t$pw\t$st\t$nq\t$PWD/$PR/$t/old\n" >> $R/lstA.tsv     # original run -> old tree, new domains
  ln -s $PWD/$R/$t/oldtree $R/cmpB/$pw/$t; printf "$t\t$pw\t$st\t$nq\t$PWD/$PR/$t\n" >> $R/lstB.tsv         # 2026-11-27 re-placement -> old tree, new domains
  if [ -d $R/$t/newtree_place ]; then
    ln -s $PWD/$R/$t/newtree_place $R/cmpC/$pw/$t; printf "$t\t$pw\t$st\t$nq\t$PWD/$PR/$t/old\n" >> $R/lstC.tsv   # original run -> rebuilt tree
    ln -s $PWD/$R/$t/newtree_place $R/cmpD/$pw/$t; printf "$t\t$pw\t$st\t$nq\t$PWD/$R/$t/oldtree\n" >> $R/lstD.tsv  # old tree -> rebuilt tree (same new domains)
  fi
done
for k in A B C D; do $PY $C/epa_compare.py $R/lst$k.tsv $R/cmp$k prefix_aliases.tsv $R/before_after_$k.tsv $R/transitions_$k.tsv; done
$PY $C/extract_diff.py $R/extraction_before_after.tsv
for t in ggpp_synthase ddgs omt_v2; do
  O=$R/$t/newtree; OLD=$PR/$t
  $PY $C/boundary.py $OLD/clade_members.tsv $O/clade_members.tsv $OLD/clade_report.json $O/clade_report.json > $R/$t/boundary.json
  case $t in
    ggpp_synthase) I=/bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi_wt_realdata/analysis/pathway_census/results/step5/carotenoid/ggpp_synthase/inputs; ARGS="--rule v1 --refs refs/carotenoid/ggpp_synthase.faa --decoys $I/decoys_in_tree.faa --members-fa $I/members_in_tree.faa" ;;
    ddgs) I=/bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi_wt_step5b/analysis/pathway_census/results/step5/other_inputs/tree_inputs/ddgs; ARGS="--rule multi --refs refs/mycosporine/ddgs.faa --decoys $I/decoys.faa --members-fa $I/members.faa --outgroup $I/outgroups.faa" ;;
    omt_v2) I=/bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi_wt_step5b/analysis/pathway_census/results/step5/other_inputs/tree_inputs/omt_v2; ARGS="--rule multi --refs $I/refs.faa --decoys $I/decoys.faa --members-fa $I/members.faa --outgroup $I/outgroups.faa" ;;
  esac
  cat $O/bootstrap_nni/bs_*.raxml.bootstraps > $O/bootstrap_nni/all.bootstraps
  $PY $C/stability_single.py $ARGS --best $O/ref.raxml.bestTree --bs $O/bootstrap_nni/all.bootstraps --out $R/$t/stability_new.json
done
echo finalize done
