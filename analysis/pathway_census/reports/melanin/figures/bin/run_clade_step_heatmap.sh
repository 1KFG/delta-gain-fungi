#!/bin/bash
# Run from analysis/pathway_census. PROVISIONAL. Builds the melanin clade-by-step heatmaps (class rows): taxonomy order and tree order.
# Labels follow the stability rule and the owner rulings of 2026-11-29 (reports/pigment_heatmap/copy_matrix_steps.tsv). mco_abr1 is drawn without
# the 254 Fet3 dual-hit proteins; the matrix is results/copy_matrix_relabel/ (rebuild: bin/build_pigment_copy_matrix.py, command in docs/superpowers/notes/2026-11-29-melanin-myco-relabel.md).
set -euo pipefail
SP=${SP:-/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/tables/species.parquet}
for ORD in taxonomy tree; do
  NAME=fig4_clade_step_heatmap_class; [ "$ORD" = tree ] && NAME=fig4b_clade_step_heatmap_class_treeorder
  /usr/bin/python3.12 reports/melanin/figures/bin/fig_clade_step_heatmap.py --set melanin \
   --matrix results/copy_matrix_relabel/melanin_copy_matrix.PROVISIONAL.tsv.zst \
   --steps-config reports/pigment_heatmap/copy_matrix_steps.tsv --modules reports/pigment_heatmap/pathway_modules.DRAFT.tsv \
   --species-parquet "$SP" --class-order reports/pigment_heatmap/tables/tree_vs_taxonomy/class_order_compare.tsv --order "$ORD" --min-n 25 \
   --note-below "Grey: family present, not a placed call (owner ruling 2026-11-29, stability rule). The percent is the share of genomes with a protein in the step's placement target." \
   --note-below "t4hn_reductase (grey): the target region exists in 48 of 100 bootstrap trees (rule: at least 80)." \
   --note-below "ayg1 and tyrosinase (grey): the target holds 267 of 283 (94.4%) and 1,007 of 1,010 (99.7%) of the tree leaves (rule: at most 90%). The call is close to an HMM-family hit." \
   --note-below "hppd, hmga (grey): the target holds 662 of 667 and 75 of 76 leaves (99.3% and 98.7%). Family present before the rule was applied." \
   --note-below "Dagger rule (owner 2026-11-30; reports/pigment_heatmap/tables/dagger_rule.tsv): a blue step has a dagger if the target holds at least 95% of its placed candidate proteins. The share is counted on the tree call, before any later filter. Dagger: heptaketide_pks (2,123 of 2,130; 99.7%), t3hn_reductase (2,236 of 2,236), mco_abr1 (1,918 of 1,918), laccase_diphenol (402 of 402). The step stays blue. For mco_abr1 the Fet3 filter removes 254 proteins from the call after placement; the cells show the 1,664 that remain." \
   --note-below "No dagger (below 95%): scytalone_dehydratase 93.8% (8,050 of 8,583), aspulvinone_e_synthase 49.4%, laccase_abr2 39.5%, thn_synthase 44.1%, hexaketide_pks 7.2%, asp_melanin_tyrosinase 1.7%." \
   --note-below "laccase_abr2 (blue, flag): the target region exists in 100 of 100 bootstrap trees; the median Jaccard of the leaf set with the target is 0.317 (flag below 0.5). The leaf set is not stable. The step keeps the target label." \
   --note-below "PKS steps (full-length joint tree): the target exists in 88 (thn_synthase), 99 (hexaketide_pks) and 81 (heptaketide_pks) of 100 NNI bootstrap trees. heptaketide_pks is 1 tree above the 80 line." \
   --name "$NAME" --out-dir reports/melanin/figures/out
done
