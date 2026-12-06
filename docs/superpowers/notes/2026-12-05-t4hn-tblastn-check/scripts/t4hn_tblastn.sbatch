#!/bin/bash
#SBATCH -p intel
#SBATCH --constraint=""
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=06:00:00
#SBATCH --job-name=t4hn_tblastn
#SBATCH --output=t4hn_tblastn_%j.log
# tblastn of the t4hn_reductase references against the scaffolds of genomes where t4hn_reductase is absent and another DHN step is present.
# Required env: PC_ROOT (analysis/pathway_census). Writes results/t4hn_tblastn/hits/<locustag>.tsv.
# Scaffold FASTA is decompressed to $SCRATCH (node-local). No BASH_SOURCE is used.
set -euo pipefail
module load ncbi-blast/2.17.0+
OUT="${PC_ROOT:?}/results/t4hn_tblastn"
Q="${PC_ROOT}/refs/melanin_dhn/t4hn_reductase.faa"
TMP="${SCRATCH:?}/t4hn"
mkdir -p "$TMP" "$OUT/hits"
tail -n +2 "$OUT/manifest.tsv" | while IFS=$'\t' read -r gid scaf; do
  if [ -s "$OUT/hits/$gid.tsv" ]; then continue; fi
  zcat "$scaf" > "$TMP/$gid.fa"
  tblastn -query "$Q" -subject "$TMP/$gid.fa" -evalue 1e-5 -num_threads 8 \
    -outfmt "6 qseqid sseqid pident length qlen qstart qend sstart send evalue bitscore" \
    > "$OUT/hits/$gid.tsv.tmp"
  mv "$OUT/hits/$gid.tsv.tmp" "$OUT/hits/$gid.tsv"
  rm -f "$TMP/$gid.fa"
done
echo "done"
