#!/bin/bash
#SBATCH -p exfab
#SBATCH --gres=gpu:ada6000:1
#SBATCH -N 1 -n 1 -c 8
#SBATCH --mem=48G
#SBATCH -t 3:00:00
#SBATCH -J had_fold
#SBATCH -o /bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi/analysis/gellin_structure/all_ZZF/had_structure/logs/had_fold_%j.out
set -euo pipefail
H=/bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi/analysis/gellin_structure
D=$H/all_ZZF/had_structure
cd $D
module load foldseek/10-941cd33
PT=/bigdata/stajichlab/shared/projects/ProteinStructureTools
export HF_HOME=$PT/cache/huggingface HF_HUB_OFFLINE=1
PY=$PT/envs/esmfold-torch28/.pixi/envs/default/bin/python
[ -x "$PY" ] || PY=/bigdata/stajichlab/jstajich/envs/esmfold-torch28/bin/python
$PY $H/bin/esmfold_batch_sm89.py --fasta windows.faa --out folds --max-len 400 --backend transformers --device cuda
echo "folds: $(ls folds/*.pdb | wc -l)"
W="${SCRATCH:?}/had_fs"; mkdir -p $W
FMT=query,target,alntmscore,qtmscore,ttmscore,lddt,fident,alnlen,evalue,bits
foldseek easy-search folds $H/had_motifs/refs fs_refs.tsv $W/t1 --exhaustive-search 1 -e 10 --threads 8 --format-output $FMT
foldseek easy-search folds /srv/projects/db/foldseek/pdb fs_pdb.tsv $W/t2 --threads 8 -e 1e-3 --format-output $FMT,theader
foldseek easy-search folds /srv/projects/db/foldseek/cath fs_cath.tsv $W/t3 --threads 8 -e 1e-3 --format-output $FMT
echo done
