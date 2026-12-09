#!/bin/bash
#SBATCH --job-name=tps_esmfold2
#SBATCH --account=preempt
#SBATCH --partition=preempt_gpu
#SBATCH --qos=gpu
#SBATCH --gres=gpu:a100:1
#SBATCH --cpus-per-task=4
#SBATCH --mem=64G
#SBATCH --time=02:00:00
#SBATCH --output=/bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi/analysis/terpene_evolution/logs_struct/esmfold2_%j.log
# Third structure predictor (no MSA) for the five TPS leads. Inputs: refs/af3/inputs/*.json.
module load cuda
ROOT=/bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi/analysis/terpene_evolution
export PYTHONNOUSERSITE=1
cd "$ROOT"
/opt/linux/rocky/8.x/x86_64/pkgs/esm/3.5.0/env/bin/python3 scripts/esmfold2_predict.py
