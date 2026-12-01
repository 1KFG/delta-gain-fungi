#!/bin/bash
#SBATCH -p intel
#SBATCH -c 4
#SBATCH --mem=16G
#SBATCH -t 01:00:00
#SBATCH -J pig_copy
#SBATCH -o /bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi_wt_melanin/analysis/pathway_census/results/copy_matrix/slurm-%j.out
# Run: PC_ROOT=<analysis/pathway_census> sbatch slurm/pigment_copy_matrix.sbatch   (no BASH_SOURCE use)
set -euo pipefail
: "${PC_ROOT:?}"
cd "$PC_ROOT"
BASE=/bigdata/stajichlab/shared/projects/BFD
/usr/bin/python3.12 bin/build_pigment_copy_matrix.py \
  --config reports/pigment_heatmap/copy_matrix_steps.tsv \
  --root mel=$PC_ROOT/results \
  --root s5b=$BASE/DeltaGain_Fungi_wt_step5b/analysis/pathway_census/results \
  --root rd=$BASE/DeltaGain_Fungi_wt_realdata/analysis/pathway_census/results \
  --search-dir melanin=$PC_ROOT/results/search/melanin_myco_full \
  --search-dir mycosporine=$PC_ROOT/results/search/melanin_myco_full \
  --search-dir carotenoid=$BASE/DeltaGain_Fungi_wt_realdata/analysis/pathway_census/results/search/carotenoid_full \
  --genomes $BASE/DeltaGain_Fungi_wt_step5b/analysis/pathway_census/results/genomes.tsv.zst \
  --prefix-aliases prefix_aliases.tsv \
  --pathway-set melanin --pathway-set mycosporine --pathway-set carotenoid \
  --out-dir results/copy_matrix
