#!/usr/bin/bash
#SBATCH -J valid_ftm
#SBATCH -p highclock
#SBATCH -c 8
#SBATCH --mem=16G
#SBATCH -t 1:00:00
#SBATCH -o /bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/validated_clusters_search_20261201/run_ftm.%j.log
set -euo pipefail
module load diamond/2.1.12
W=/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/validated_clusters_search_20261201
R=/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs
/usr/bin/python3.12 -I $W/cluster_search.py --queries $W/queries_BGC0000356.faa --core ftmA --locustags $W/panel67_locustags.txt --samples /bigdata/stajichlab/shared/projects/BFD/Fungi_BFD/samples.csv --pepdir $R/input/pep --gffdir $R/input/gff3 --out $W/out_BGC0000356 --threads 8 --min-genes 4 | tail -2
