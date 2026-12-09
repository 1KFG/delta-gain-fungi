#!/bin/bash
#SBATCH -p short -c 8 --mem=48G -t 2:00:00 -J share_C -o /bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi_wt_sharing/analysis/bgc_subset/sharing/logs/share_C_%j.log
cd /bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi_wt_sharing/analysis/bgc_subset/sharing
/usr/bin/python3.12 stage_c.py
