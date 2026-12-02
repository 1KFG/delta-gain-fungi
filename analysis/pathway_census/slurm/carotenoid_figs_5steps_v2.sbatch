#!/bin/bash
#SBATCH -p intel
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=01:00:00
#SBATCH --job-name=cfig5v2
#SBATCH --output=cfig5v2_%j.log
# Redraw carotenoid figures 9, 10, 11, 13, 13b and 15 from the five-step v2 run. Required env: PC_ROOT (analysis/pathway_census). No BASH_SOURCE.
set -euo pipefail
cd "${PC_ROOT:?}"
B=/bigdata/stajichlab/shared/projects/BFD
O=results/gainloss/carotenoid_noMicro_blasto_5steps_v2
FB=reports/carotenoid/figures/bin
OUT=reports/carotenoid/figures/out
module unload R 2>/dev/null || true
module load R/4.2.0
Rscript $FB/fig9_tree_presence_5steps.R $O $OUT phytoene_desaturase,cart fig9_tree_presence
Rscript $FB/fig10_gain_loss_counts_5steps.R $O $OUT phytoene_desaturase,cart fig10_gain_loss_counts
Rscript $FB/fig11_co_events_5steps.R $O $OUT phytoene_desaturase,cart fig11_co_events
Rscript $FB/fig13_null_co_events_5steps.R ${O}_null stationary_match0.1 $OUT fig13b_null_co_events_prevalence_matched "null matched to observed prevalence (+-10%)"
# Figure 15: rule-cutoff hits taken from the floor-150 search (contains every hit >= 150 bits, so also the >= 369.3 hits)
S=results/step5/pigment_v2/ggpp_synthase
/usr/bin/python3.12 bin/placed_vs_hits_by_class.py --step ggpp_synthase --rule-search-dir results/search/ggpp_floor150_v2 \
  --low-search-dir results/search/ggpp_floor150_v2 --rule-cutoff 369.3 --low-cutoff 150 --assigned $S/oldtree/assigned.PROVISIONAL.tsv \
  --placements-detail $S/oldtree/placements_detail.tsv --candidates-step $S/oldtree/candidates_step.tsv \
  --species $B/Fungi_BFD_runs/tables/species.parquet --out-dir $O/placed_vs_hits_fig15
/usr/bin/python3.12 $FB/fig_placed_vs_hits.py --by-class $O/placed_vs_hits_fig15/by_class.tsv --out-dir $OUT
