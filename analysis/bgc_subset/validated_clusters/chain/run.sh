#!/usr/bin/bash
#SBATCH -J chain_valid
#SBATCH -p short
#SBATCH -c 8
#SBATCH --mem=24G
#SBATCH -t 2:00:00
#SBATCH -o /bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/validated_clusters_chain_20261202/run.%j.log
set -euo pipefail
module load diamond/2.1.12
W=/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/validated_clusters_chain_20261202
V=/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/validated_clusters_search_20261201
R=/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs
S=/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD/samples.csv
while IFS=$'\t' read -r b anchor mg; do
  echo "== $b anchor $anchor min_genes $mg"
  /usr/bin/python3.12 -I $W/cluster_search.py --queries $V/queries_$b.faa --core $anchor --locustags $W/genomes_$b.txt --samples $S --pepdir $R/input/pep --gffdir $R/input/gff3 --out $W/out_$b --threads 8 --min-genes $mg | tail -3
done <<'LIST'
BGC0000070	ADI24953.1	11
BGC0000818	AGC83576.1	9
BGC0001677	API82664.1	4
LIST
