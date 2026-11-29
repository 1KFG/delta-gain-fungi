#!/bin/bash
# Run from analysis/pathway_census. PROVISIONAL. Builds the carotenoid clade-by-step heatmap (class rows, taxonomy order).
# First rebuild the matrix (about 1 min on the login node) with the command in docs/superpowers/notes/2026-11-28-carotenoid-heatmap.md.
set -euo pipefail
SP=${SP:-/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/tables/species.parquet}
D=results/copy_matrix_carotenoid_heatmap
/usr/bin/python3.12 reports/melanin/figures/bin/fig_clade_step_heatmap.py --set carotenoid \
 --matrix $D/carotenoid_copy_matrix.PROVISIONAL.tsv.zst --hit-copies $D/carotenoid_hit_copies.PROVISIONAL.tsv.zst \
 --steps-config reports/carotenoid/figures/bin/carotenoid_heatmap_steps.tsv --modules reports/pigment_heatmap/pathway_modules.DRAFT.tsv \
 --species-parquet "$SP" --class-order reports/pigment_heatmap/tables/tree_vs_taxonomy/class_order_compare.tsv --order taxonomy --min-n 25 \
 --note-below "ggpp_synthase (grey): percent = genomes with a call in the target of the OLD tree (21,958 genomes). The target is unstable under bootstrap on all trees tested, so it is family present, not placed." \
 --note-below "ylo1, crtr, astaxanthin_synthase (grey): percent = genomes with at least one search hit. No placement. ylo1 and crtr: at the cutoff used (crtr 68.1 bits, family present)." \
 --note-below "astaxanthin_synthase: floor 300 bits, 4,459 hits in 1,937 of 23,376 genomes. The target holds only the 2 references, so these are search hits only." \
 --note-below "cars and tsp3 (‡) are one protein set (319 of 319 tsp3 proteins are also cars proteins), so their columns are not independent. carx cannot be placed and is not shown." \
 --name fig_clade_step_heatmap_class --out-dir reports/carotenoid/figures/out
