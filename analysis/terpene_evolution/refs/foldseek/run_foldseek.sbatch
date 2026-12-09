#!/bin/bash
#SBATCH --job-name=tps_foldseek
#SBATCH --account=stajichlab
#SBATCH --partition=stajichlab
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=04:00:00
#SBATCH --output=/bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi/analysis/terpene_evolution/logs_struct/foldseek_%j.log
module load foldseek/10-941cd33
ROOT=/bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi/analysis/terpene_evolution
TMP="${SCRATCH:?}/foldseek_tmp"
mkdir -p "$TMP" "$ROOT/results/foldseek"
FMT="query,target,pident,alnlen,evalue,bits,qtmscore,ttmscore,lddt,theader"
for DB in pdb afproteome; do
  foldseek easy-search "$ROOT/refs/foldseek/query" "/srv/projects/db/foldseek/$DB" \
    "$ROOT/results/foldseek/hits_$DB.tsv" "$TMP" --threads 8 -e 1e-3 --max-seqs 300 \
    --format-output "$FMT" 
done
