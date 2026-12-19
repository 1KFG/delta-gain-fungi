#!/bin/bash
#SBATCH -p exfab
#SBATCH --gres=gpu:ada6000:1
#SBATCH -N 1 -n 1 -c 4
#SBATCH --mem=32G
#SBATCH -t 8:00:00
#SBATCH -J gll_divscan
#SBATCH -o /bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi/analysis/gellin_structure/all_ZZF/divergent_scan/logs/scan_%j.out
set -euo pipefail
cd /bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi/analysis/gellin_structure/all_ZZF/divergent_scan
PT=/bigdata/stajichlab/shared/projects/ProteinStructureTools
export HF_HOME=$PT/cache/huggingface HF_HUB_OFFLINE=1
PY=$PT/envs/esmfold-torch28/.pixi/envs/default/bin/python
[ -x "$PY" ] || PY=/bigdata/stajichlab/jstajich/envs/esmfold-torch28/bin/python
$PY scan_windows.py
