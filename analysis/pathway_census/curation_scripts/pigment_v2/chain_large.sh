#!/bin/bash
# Larger trees for ggpp_synthase and omt_v2 (2026-11-28). Run from analysis/pathway_census. usage: chain_large.sh <tree>
# Same method as chain.sh rebuild, but the cap of representatives and the clustering identity are changed so the draw has about 2x the leaves
# (identity must go UP, not down, to give more clusters: see results/step5/pigment_v2_large/scan/cluster_scan.tsv).
#   ggpp_synthase: identity 0.6 (1291 clusters), cap 650    omt_v2: identity 0.8 (838 clusters), cap 600
# Input domains = the fixed extraction of pigment_v2. Outputs in results/step5/pigment_v2_large/<tree>/ (newtree, newtree_place). 100 NNI bootstrap (20 tasks x 5).
set -euo pipefail
export PC_ROOT=$PWD
R=$PWD/results/step5/pigment_v2; L=$PWD/results/step5/pigment_v2_large; B=/bigdata/stajichlab/shared/projects/BFD
SB="sbatch --parsable --export=ALL -p intel"
T=$1; O=$L/$T/newtree; mkdir -p $O
case $T in
 ggpp_synthase) I=$B/DeltaGain_Fungi_wt_realdata/analysis/pathway_census/results/step5/carotenoid/ggpp_synthase/inputs; CAP=650
   V="PC_PATHWAY=carotenoid PC_STEP=ggpp_synthase PC_CLADES=v1 PC_MIN_SEQ_ID=0.6 PC_REFS_FA=$PWD/refs/carotenoid/ggpp_synthase.faa PC_DECOYS_FA=$I/decoys_in_tree.faa PC_MEMBERS_FA=$I/members_in_tree.faa" ;;
 omt_v2) I=$B/DeltaGain_Fungi_wt_step5b/analysis/pathway_census/results/step5/other_inputs/tree_inputs/omt_v2; CAP=600
   V="PC_PATHWAY=mycosporine PC_STEP=omt PC_CLADES=multi PC_MIN_SEQ_ID=0.8 PC_REFS_FA=$I/refs.faa PC_DECOYS_FA=$I/decoys.faa PC_MEMBERS_FA=$I/members.faa PC_OUTGROUP_FA=$I/outgroups.faa PC_OUTGROUP_ROLE=tree_outgroup" ;;
esac
ST=$(echo "$V" | sed 's/.*PC_STEP=\([a-z_0-9]*\).*/\1/'); PW=$(echo "$V" | sed 's/.*PC_PATHWAY=\([a-z_0-9]*\).*/\1/')
RJ=$(env $V PC_OUT=$O PC_DOMAINS=$R/$T/domains.faa PC_COORDS=$R/$T/domain_coords.tsv PC_MAX_REPS=$CAP PC_RAXML_THREADS=4 $SB -c 4 --mem=12G -t 36:00:00 -J lrb_$T -D $O $PWD/curation_scripts/pigment_v2/rebuild.sbatch)
BJ=$(PC_OUT=$O PC_BS_PER_TASK=5 PC_BS_EXTRA='--opt-topology nni' PC_BS_DIR=bootstrap_nni PC_BS_SEED_BASE=3000 $SB -c 1 --mem=4G -t 36:00:00 --array=1-20%4 -J lbs_$T -D $O --dependency=afterok:$RJ $PWD/slurm/step5_bootstrap_joint.sbatch)
cat > $L/$T/mk_newtree_place.sh <<EOS
#!/bin/bash
set -e
cp $R/$T/candidates_step.tsv $O/
PC_SRC=$O PC_OUT=$L/$T/newtree_place PC_PATHWAY=$PW PC_STEP=$ST bash $PWD/curation_scripts/pigment_v2/epa999.sbatch
EOS
PJ=$($SB -c 2 --mem=12G -t 12:00:00 -J lpn_$T -D $L/$T --dependency=afterok:$RJ $L/$T/mk_newtree_place.sh)
echo "$T rebuild=$RJ boot=$BJ place_new=$PJ" | tee -a $L/jobs.txt
