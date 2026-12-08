#!/bin/bash
#SBATCH --job-name=tps_fs_align
#SBATCH --account=stajichlab
#SBATCH --partition=stajichlab
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=04:00:00
#SBATCH --output=/bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi/analysis/terpene_evolution/logs_struct/foldseek_align_%j.log
# Alignment-level Foldseek search: Boltz-2 top models (refs/foldseek/query) and AF3 top models (refs/foldseek/query_af3).
# Output adds query/target positions and aligned sequences, so motif residues can be mapped to the experimental structures.
module load foldseek/10-941cd33
ROOT=/bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi/analysis/terpene_evolution
TMP="${SCRATCH:?}/foldseek_align_tmp"
mkdir -p "$TMP" "$ROOT/results/foldseek"
FMT="query,target,qstart,qend,tstart,tend,qaln,taln,qtmscore,ttmscore,lddt,pident,evalue,bits,theader"
for SET in boltz af3; do
  if [ "$SET" = boltz ]; then Q="$ROOT/refs/foldseek/query"; else Q="$ROOT/refs/foldseek/query_af3"; fi
  for DB in pdb afproteome; do
    foldseek easy-search "$Q" "/srv/projects/db/foldseek/$DB" \
      "$ROOT/results/foldseek/align_${SET}_${DB}.tsv" "$TMP" --threads 8 -e 1e-3 --max-seqs 300 \
      --format-output "$FMT"
  done
done
