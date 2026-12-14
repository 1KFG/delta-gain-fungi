#!/bin/bash
#SBATCH -p exfab
#SBATCH --gres=gpu:ada6000:1
#SBATCH -N 1 -n 1 -c 8
#SBATCH --mem=64G
#SBATCH -t 6:00:00
#SBATCH -J gellin_boltz
#SBATCH -o logs/gellin_boltz_%j.out
set -euo pipefail
cd "$GELLIN_DIR"
export PYTHONNOUSERSITE=1
BZ=${HPCC_MODULES:?}/boltz/2.2.1/env/bin/boltz
source /bigdata/stajichlab/shared/projects/ProteinStructureTools/etc/paths.sh
$BZ predict boltz_in --cache "$BOLTZ_CACHE" --out_dir boltz_out --accelerator gpu --devices 1 \
  --recycling_steps 3 --diffusion_samples 3 --output_format pdb --override
