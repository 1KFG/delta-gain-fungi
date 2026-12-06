#!/bin/bash
#SBATCH --job-name=tps_af3
#SBATCH --account=preempt
#SBATCH --partition=preempt_gpu
#SBATCH --gres=gpu:ada6000:1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=06:00:00
#SBATCH --array=0-4
#SBATCH --output=/bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi/analysis/terpene_evolution/logs_struct/af3_%A_%a.log
ROOT=/bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi/analysis/terpene_evolution
SING=/opt/linux/rocky/8.x/x86_64/pkgs/alphafold/3.0.2/alphafold.sif
MODEL_DIR=/bigdata/operations/pkgadmin/srv/projects/db/alphafold/3.0.0/model
LEADS=(F9AA3594_007059 FE07DE89_001247 F1A56572_007291 F030C0CF_010588 F761510C_008657)
LEAD=${LEADS[$SLURM_ARRAY_TASK_ID]}
OUT="$ROOT/results/af3/$LEAD"
mkdir -p "$OUT"
module load singularity/3.9.3
singularity exec --nv -B /bigdata "$SING" python3 /app/alphafold/run_alphafold.py \
  --json_path="$ROOT/refs/af3/inputs/$LEAD.json" \
  --model_dir="$MODEL_DIR" \
  --output_dir="$OUT" \
  --run_data_pipeline=false \
  --num_diffusion_samples=5 \
  --jax_compilation_cache_dir="${SCRATCH:?}/jax_cache"
