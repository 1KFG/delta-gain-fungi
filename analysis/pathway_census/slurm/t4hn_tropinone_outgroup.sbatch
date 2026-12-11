#!/bin/bash
#SBATCH -p intel
#SBATCH --constraint=""
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=06:00:00
#SBATCH --job-name=t4hn_tropinone_outgroup
#SBATCH --output=t4hn_tropinone_outgroup_%j.log
# t4hn_reductase placement with a tropinone-type outgroup (6 reviewed plant tropinone reductases, one per genus).
# Input: tropinone_outgroup/combined_input.faa (92 target and reference sequences, incl. F12E855A, no pruning, + 17 FabG).
# Required env: PC_ROOT (analysis/pathway_census). Writes to results/t4hn_tblastn/overlap_check/tropinone_outgroup/.
set -euo pipefail
module load mafft/7.505
module load iqtree/3.0.1
OUT="${PC_ROOT:?}/results/t4hn_tblastn/overlap_check/tropinone_outgroup"
TMP="${SCRATCH:?}/tropinone_outgroup"
mkdir -p "$TMP"
cd "$TMP"
cp "$OUT/combined_input.faa" .
mafft --auto --thread 8 combined_input.faa > combined_aln.faa
cp combined_aln.faa "$OUT/combined_aln.faa"
iqtree3 -s combined_aln.faa -m Q.PFAM+I+G4 -B 1000 -T 8 --prefix placement5 -quiet
cp placement5.treefile placement5.contree placement5.iqtree placement5.log "$OUT/"
echo "done"
