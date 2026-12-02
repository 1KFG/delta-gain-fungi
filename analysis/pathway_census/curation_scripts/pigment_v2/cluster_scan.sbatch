#!/bin/bash
# Count mmseqs2 clusters of the v2 domains at several identities (2026-11-28). Env: PC_ROOT.
#SBATCH -p intel
#SBATCH -c 2
#SBATCH --mem=8G
#SBATCH -t 2:00:00
set -euo pipefail
: "${PC_ROOT:?}"
set +eu; module load mmseqs2/17-b804f; set -eu
R=$PC_ROOT/results/step5/pigment_v2; O=$PC_ROOT/results/step5/pigment_v2_large/scan
W="${SCRATCH:?}/scan"; mkdir -p $W
for t in ggpp_synthase omt_v2; do for id in 0.5 0.6 0.7 0.8 0.9; do
  rm -rf $W/tmp; mmseqs easy-cluster $R/$t/domains.faa $W/c_${t}_$id $W/tmp --min-seq-id $id -c 0.8 --cov-mode 0 --threads 2 > $W/log 2>&1
  printf "%s\t%s\t%s\n" $t $id $(cut -f1 $W/c_${t}_${id}_cluster.tsv | sort -u | wc -l) | tee -a $O/cluster_scan.tsv
done; done
