#!/bin/bash
#SBATCH -p intel
#SBATCH --constraint=""
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=06:00:00
#SBATCH --job-name=t4hn_carpinus_outgroup
#SBATCH --output=t4hn_carpinus_outgroup_%j.log
# t4hn_reductase placement with a outgroup A0A5N6KZA8 (Carpinus), plus 6 plant tropinone reductases as copies.
# Input: carpinus_outgroup/combined_input.faa (92 target and reference sequences, incl. F12E855A, no pruning; 6 plant tropinone reductases as copies; outgroup CARPINUS_A0A5N6KZA8).
# Required env: PC_ROOT (analysis/pathway_census). Writes to results/t4hn_tblastn/overlap_check/carpinus_outgroup/.
set -euo pipefail
module load mafft/7.505
module load iqtree/3.0.1
OUT="${PC_ROOT:?}/results/t4hn_tblastn/overlap_check/carpinus_outgroup"
TMP="${SCRATCH:?}/carpinus_outgroup"
mkdir -p "$TMP"
cd "$TMP"
cp "$OUT/combined_input.faa" .
mafft --auto --thread 8 combined_input.faa > combined_aln.faa
cp combined_aln.faa "$OUT/combined_aln.faa"
iqtree3 -s combined_aln.faa -m Q.PFAM+I+G4 -B 1000 -T 8 --prefix placement6 -quiet
cp placement6.treefile placement6.contree placement6.iqtree placement6.log "$OUT/"
echo "done"
