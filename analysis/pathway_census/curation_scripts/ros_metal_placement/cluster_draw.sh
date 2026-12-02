#!/bin/bash
# mmseqs2 clustering of domains.faa at a given identity, then the step-stratified draw. From analysis/pathway_census:
#   OUT=<folder> ID=0.7 SCORES=<scores groups tsv> cluster_draw.sh      (runs in the current allocation; SLURM_CPUS_PER_TASK threads)
set -euo pipefail
: "${OUT:?}" "${ID:?}" "${SCORES:?}" "${SCRATCH:?}"
set +eu; module load mmseqs2/17-b804f; module load zstd 2>/dev/null; set -eu
CPUS=${SLURM_CPUS_PER_TASK:-4}; W=$SCRATCH/clu_$$; mkdir -p $W
mmseqs easy-cluster $OUT/domains.faa $W/clu $W/tmp --min-seq-id $ID -c 0.8 --cov-mode 0 --threads $CPUS > $W/mmseqs.out 2>&1
cp $W/clu_cluster.tsv $OUT/clusters.tsv; mmseqs version > $OUT/mmseqs.version; zstd -qf -T0 $OUT/clusters.tsv
wc -l < $OUT/clusters.tsv; cut -f1 $OUT/clusters.tsv | sort -u | wc -l
/usr/bin/python3.12 curation_scripts/ros_metal_placement/stratified_reps.py --clusters $OUT/clusters.tsv.zst --scores $SCORES \
  --genomes results/manifests/genomes.corrected.tsv.zst --max-reps 300 --out-ids $OUT/stratified_rep_ids.txt \
  --out-json $OUT/stratified_reps_summary.json --out-report $OUT/stratified_reps_by_phylum.tsv --step5-place $PWD/bin/step5_place.py
rm -rf $W
