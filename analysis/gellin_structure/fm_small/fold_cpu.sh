#!/bin/bash
#SBATCH -p short
#SBATCH -N 1 -n 1 -c 16
#SBATCH --mem=64G
#SBATCH -t 2:00:00
#SBATCH -J gll_small_fold_cpu
#SBATCH -o /bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi_wt_gellin_fm/analysis/gellin_structure/fm_small/fold_%j.out
# ESMFold of the 19 new chytrid domains on CPU: the GPU queue estimate was about 10 h, and the 19 domains are 93-161 aa.
set -euo pipefail
G=/bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi_wt_gellin_fm/analysis/gellin_structure
cd $G
PT=/bigdata/stajichlab/shared/projects/ProteinStructureTools
export HF_HOME=$PT/cache/huggingface HF_HUB_OFFLINE=1 OMP_NUM_THREADS=16
PY=$PT/envs/esmfold-torch28/.pixi/envs/default/bin/python
$PY bin/esmfold_batch_sm89.py --fasta fm_small/new_domains.fa --out fm_small/pdb --max-len 200 --backend transformers --device cpu
echo "PDB files: $(ls fm_small/pdb/*.pdb | wc -l)"
