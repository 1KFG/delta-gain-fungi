#!/bin/bash
#SBATCH -p short -c 8 --mem=32G -t 2:00:00 -J share_A -o /bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi/analysis/bgc_subset/sharing/logs/share_A_%j.log
# Needs python3.12 with duckdb, numpy, pandas, pyarrow in the user site.
cd /bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi/analysis/bgc_subset/sharing
/usr/bin/python3.12 build_sharing.py /bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi/analysis/bgc_subset/sharing/results
