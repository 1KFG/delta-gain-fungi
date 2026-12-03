#!/usr/bin/bash -l
#SBATCH -p highclock -N 1 -n 1 -c 2 --mem 8gb --time 1:00:00
#SBATCH --out /bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/validated_clusters_bfdwide_20261202/logs/reduce.%j.log
set -euo pipefail
/usr/bin/python3.12 /bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/validated_clusters_bfdwide_20261202/reduce.py
