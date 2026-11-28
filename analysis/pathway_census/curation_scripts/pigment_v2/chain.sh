#!/bin/bash
# Submit the dependent jobs of the pigment v2 run (2026-11-28). Run from analysis/pathway_census.
# usage: chain.sh place_old <tree> <pathway> <step> <extract job id>   -> epa-ng 0.999 placement of the new domains on the OLD tree (copy of pigment_replace/<tree>)
#        chain.sh rebuild <tree> <extract job id>                        -> rebuild (ggpp_synthase, ddgs, omt_v2), 10 NNI bootstrap tasks x 5, placement on the new tree
set -euo pipefail
export PC_ROOT=$PWD
R=$PWD/results/step5/pigment_v2; B=/bigdata/stajichlab/shared/projects/BFD
SB="sbatch --parsable --export=ALL -p intel"
case $1 in
place_old)
  T=$2; PW=$3; ST=$4; EJ=$5; S=$R/$T/oldtree_src
  cat > $R/$T/mk_oldtree_src.sh <<EOS
#!/bin/bash
set -e
mkdir -p $S
for f in ref_set.trim.afa ref.raxml.bestTree ref.raxml.bestModel clade_members.tsv; do cp $PWD/results/step5/pigment_replace/$T/\$f $S/; done
cp $R/$T/domains.faa $R/$T/candidates_step.tsv $S/
PC_SRC=$S PC_OUT=$R/$T/oldtree PC_PATHWAY=$PW PC_STEP=$ST bash $PWD/curation_scripts/pigment_v2/epa999.sbatch
EOS
  $SB -c 2 --mem=6G -t 4:00:00 -J po_$T -D $R/$T --dependency=afterok:$EJ $R/$T/mk_oldtree_src.sh ;;
rebuild)
  T=$2; EJ=$3; O=$R/$T/newtree; mkdir -p $O
  case $T in
   ggpp_synthase) I=$B/DeltaGain_Fungi_wt_realdata/analysis/pathway_census/results/step5/carotenoid/ggpp_synthase/inputs
     V="PC_PATHWAY=carotenoid PC_STEP=ggpp_synthase PC_CLADES=v1 PC_MIN_SEQ_ID=0.5 PC_REFS_FA=$PWD/refs/carotenoid/ggpp_synthase.faa PC_DECOYS_FA=$I/decoys_in_tree.faa PC_MEMBERS_FA=$I/members_in_tree.faa" ;;
   ddgs) I=$B/DeltaGain_Fungi_wt_step5b/analysis/pathway_census/results/step5/other_inputs/tree_inputs/ddgs
     V="PC_PATHWAY=mycosporine PC_STEP=ddgs PC_CLADES=multi PC_MIN_SEQ_ID=0.8 PC_REFS_FA=$PWD/refs/mycosporine/ddgs.faa PC_DECOYS_FA=$I/decoys.faa PC_MEMBERS_FA=$I/members.faa PC_OUTGROUP_FA=$I/outgroups.faa PC_OUTGROUP_ROLE=tree_outgroup" ;;
   omt_v2) I=$B/DeltaGain_Fungi_wt_step5b/analysis/pathway_census/results/step5/other_inputs/tree_inputs/omt_v2
     V="PC_PATHWAY=mycosporine PC_STEP=omt PC_CLADES=multi PC_MIN_SEQ_ID=0.7 PC_REFS_FA=$I/refs.faa PC_DECOYS_FA=$I/decoys.faa PC_MEMBERS_FA=$I/members.faa PC_OUTGROUP_FA=$I/outgroups.faa PC_OUTGROUP_ROLE=tree_outgroup" ;;
  esac
  ST=$(echo "$V" | sed 's/.*PC_STEP=\([a-z_0-9]*\).*/\1/'); PW=$(echo "$V" | sed 's/.*PC_PATHWAY=\([a-z_0-9]*\).*/\1/')
  RJ=$(env $V PC_OUT=$O PC_DOMAINS=$R/$T/domains.faa PC_COORDS=$R/$T/domain_coords.tsv PC_MAX_REPS=300 PC_RAXML_THREADS=4 $SB -c 4 --mem=8G -J rb_$T -D $O --dependency=afterok:$EJ $PWD/curation_scripts/pigment_v2/rebuild.sbatch)
  BJ=$(PC_OUT=$O PC_BS_PER_TASK=5 PC_BS_EXTRA='--opt-topology nni' PC_BS_DIR=bootstrap_nni $SB -c 1 --mem=4G --array=1-10%4 -J bs_$T -D $O --dependency=afterok:$RJ $PWD/slurm/step5_bootstrap_joint.sbatch)
  cat > $R/$T/mk_newtree_place.sh <<EOS
#!/bin/bash
set -e
cp $R/$T/candidates_step.tsv $O/
PC_SRC=$O PC_OUT=$R/$T/newtree_place PC_PATHWAY=$PW PC_STEP=$ST bash $PWD/curation_scripts/pigment_v2/epa999.sbatch
EOS
  PJ=$($SB -c 2 --mem=6G -t 4:00:00 -J pn_$T -D $R/$T --dependency=afterok:$RJ $R/$T/mk_newtree_place.sh)
  echo "$T rebuild=$RJ boot=$BJ place_new=$PJ" ;;
esac
