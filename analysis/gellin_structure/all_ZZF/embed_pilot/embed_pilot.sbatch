#!/bin/bash
#SBATCH -p exfab
#SBATCH --gres=gpu:ada6000:1
#SBATCH -N 1 -n 1 -c 4
#SBATCH --mem=24G
#SBATCH -t 1:00:00
#SBATCH -J gll_embed
#SBATCH -o /bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi/analysis/gellin_structure/all_ZZF/embed_pilot/logs/embed_%j.out
set -euo pipefail
cd /bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi/analysis/gellin_structure/all_ZZF/embed_pilot
PT=/bigdata/stajichlab/shared/projects/ProteinStructureTools
export HF_HOME=$PT/cache/huggingface HF_HUB_OFFLINE=1
PY=$PT/envs/esmfold-torch28/.pixi/envs/default/bin/python
[ -x "$PY" ] || PY=/bigdata/stajichlab/jstajich/envs/esmfold-torch28/bin/python
$PY embed_esm2.py
module load hmmer/3.4
hmmsearch --noali -E 10 --domE 10 --tblout hmm_scores.tbl ../gll_bfd_wide/gll.hmm domains.faa > /dev/null
echo done
