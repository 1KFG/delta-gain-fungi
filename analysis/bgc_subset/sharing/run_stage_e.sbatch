#!/bin/bash
#SBATCH -p short -c 8 --mem=24G -t 1:00:00 -J share_E -o /bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi_wt_sharing/analysis/bgc_subset/sharing/logs/share_E_%j.log
cd /bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi_wt_sharing/analysis/bgc_subset/sharing
/usr/bin/python3.12 stage_e.py
