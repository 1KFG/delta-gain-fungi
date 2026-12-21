#!/bin/bash
#SBATCH -p exfab
#SBATCH --gres=gpu:ada6000:1
#SBATCH -N 1 -n 1 -c 8
#SBATCH --mem=48G
#SBATCH -t 2:00:00
#SBATCH -J gll401_fold
#SBATCH -o /bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi_wt_gellin_fm/analysis/gellin_structure/fm401/fold_%j.out
set -euo pipefail
G=/bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi_wt_gellin_fm/analysis/gellin_structure
cd $G
PT=/bigdata/stajichlab/shared/projects/ProteinStructureTools
export HF_HOME=$PT/cache/huggingface HF_HUB_OFFLINE=1
PY=$PT/envs/esmfold-torch28/.pixi/envs/default/bin/python
$PY bin/esmfold_batch_sm89.py --fasta fm401/domains_safe.fa --out fm401/pdb --max-len 200 --backend transformers --device cuda
echo "PDB files: $(ls fm401/pdb/*.pdb | wc -l)"
