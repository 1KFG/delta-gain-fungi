#!/bin/bash
# Run from analysis/pathway_census. PROVISIONAL. Builds the mycosporine clade-by-step heatmap (class rows, taxonomy order).
set -euo pipefail
SP=${SP:-/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/tables/species.parquet}
/usr/bin/python3.12 reports/melanin/figures/bin/fig_clade_step_heatmap.py --set mycosporine \
 --matrix results/copy_matrix/mycosporine_copy_matrix.PROVISIONAL.tsv.zst --hit-copies results/copy_matrix/mycosporine_hit_copies.PROVISIONAL.tsv.zst \
 --steps-config reports/mycosporine/figures/bin/mycosporine_heatmap_steps.tsv --modules reports/pigment_heatmap/pathway_modules.DRAFT.tsv \
 --species-parquet "$SP" --class-order reports/pigment_heatmap/tables/tree_vs_taxonomy/class_order_compare.tsv --order taxonomy --min-n 25 \
 --footnote "omt (blue, ‡): target again by owner ruling 2026-11-29. Percent = genomes with a call in the target of the old omt_v2 tree (single reference; 10,446 genomes)." \
 --footnote "omt leaf-set flag: on the rebuilt 50-leaf tree the target leaf set is not stable (median Jaccard 0.09; old tree 0.93). The target is a tree region, not a set of tested enzymes." \
 --footnote "ddgs (†): the target holds 8,864 of 8,865 placed candidate proteins (99.99%; rule: at least 95%). omt (‡) has 11,730 of 14,433 (81.3%) and no dagger." \
 --footnote "atp_grasp_ligase (grey): percent = genomes with at least one HMM hit at the cutoff. No placement." \
 --name fig_clade_step_heatmap_class --out-dir reports/mycosporine/figures/out
