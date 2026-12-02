#!/usr/bin/bash
#SBATCH -J valid_clusters
#SBATCH -p highclock
#SBATCH -c 8
#SBATCH --mem=16G
#SBATCH -t 2:00:00
#SBATCH -o /bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/validated_clusters_search_20261201/run.%j.log
set -euo pipefail
module load diamond/2.1.12
W=/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/validated_clusters_search_20261201
R=/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs
S=/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD/samples.csv
tail -n +2 $W/anchors.tsv | while IFS=$'\t' read -r b comp n anchor prod aa rule mg; do
  [ -s $W/out_$b/cluster_search_by_genome.tsv.gz ] && { echo "skip $b (done)"; continue; }
  echo "== $b $comp anchor $anchor min_genes $mg"
  /usr/bin/python3.12 -I $W/cluster_search.py --queries $W/queries_$b.faa --core $anchor --locustags $W/panel67_locustags.txt --samples $S --pepdir $R/input/pep --gffdir $R/input/gff3 --out $W/out_$b --threads 8 --min-genes $mg | tail -2
done
