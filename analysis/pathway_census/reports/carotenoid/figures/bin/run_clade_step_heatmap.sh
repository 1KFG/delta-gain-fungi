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
 --note-below "Dagger rule (owner 2026-11-30; reports/pigment_heatmap/tables/dagger_rule.tsv): a blue step has a dagger if the target holds at least 95% of its placed candidate proteins. Dagger: phytoene_synthase (10,815 of 10,863; 99.6%), lycopene_cyclase (9,492 of 9,530; 99.6%), phytoene_desaturase (9,760 of 9,760), cart (5,303 of 5,303). No dagger: ggpp_synthase 67.0% (old tree), tsp2 69.8%, acaa 22.8%, cars 19.7%, tsp3 15.1%, tdh 14.4%. The single-reference steps keep their own double dagger." \
 --note-below "ggpp_synthase (blue): the target is stable by the stability rule (owner ruling 2026-11-29): it exists in 100 of 100 bootstrap trees (median Jaccard 0.70 on the old tree). The leaf-set flag (low Jaccard) applies to the rebuilt tree. Percent = old-tree target (21,958 genomes)." \
 --note-below "phytoene_synthase (blue, exception): the target exists in 74 of 100 bootstrap trees, below the 80% line. Kept as target by owner exception. phytoene_synthase and lycopene_cyclase share 9,372 target proteins (exclusivity 0.132 and 0.013): two-domain proteins, domains disjoint in 9,368 of 9,372; kept by owner exception." \
 --note-below "cars and tsp3: one protein set by decision (319 of 319 tsp3 proteins are also cars proteins), exclusivity 0.036 and 0.000. Kept by owner exception; the two columns are not independent." --note-below "ylo1 (grey): family present, not a pathway call; no placement. Percent = genomes with a hit at the cutoff used, 480.5 bits (rule value 640.7; highest decoy 358.7)." \
 --note-below "ylo1: the percent depends on the cutoff. At 640.7, Eurotiomycetes fall from 99% to 56% and Pezizomycetes from 77% to 0.6%." \
 --note-below "crtr (grey): family present; percent = genomes with a hit at the floor, 68.1 bits. No placement." \
 --note-below "astaxanthin_synthase (grey): search hits at floor 300 bits, 4,459 hits in 1,937 of 23,376 genomes. No hit lies in the target (the target holds only the 2 references)." \
 --note-below "astaxanthin_synthase: only the 12 Phaffia candidates lie near the references (report section 6f). The percent in Tremellomycetes (96%) and Agaricomycetes (75%) is not a pathway call." \
 --name fig_clade_step_heatmap_class --out-dir reports/carotenoid/figures/out
