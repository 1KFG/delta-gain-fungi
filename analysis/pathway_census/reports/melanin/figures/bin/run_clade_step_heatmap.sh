#!/bin/bash
# Run from analysis/pathway_census. PROVISIONAL. Builds the melanin clade-by-step heatmaps (class rows): taxonomy order and tree order.
set -euo pipefail
SP=${SP:-/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/tables/species.parquet}
for ORD in taxonomy tree; do
  NAME=fig4_clade_step_heatmap_class; [ "$ORD" = tree ] && NAME=fig4b_clade_step_heatmap_class_treeorder
  /usr/bin/python3.12 reports/melanin/figures/bin/fig_clade_step_heatmap.py --set melanin \
   --matrix results/copy_matrix/melanin_copy_matrix.PROVISIONAL.tsv.zst \
   --steps-config reports/pigment_heatmap/copy_matrix_steps.tsv --modules reports/pigment_heatmap/pathway_modules.DRAFT.tsv \
   --species-parquet "$SP" --class-order reports/pigment_heatmap/tables/tree_vs_taxonomy/class_order_compare.tsv --order "$ORD" --min-n 25 \
   --note-below "hppd, hmga (grey): percent = genomes with a protein in the step's placement target. The target holds nearly all candidates, so this is close to an HMM-family hit." \
   --name "$NAME" --out-dir reports/melanin/figures/out
done
