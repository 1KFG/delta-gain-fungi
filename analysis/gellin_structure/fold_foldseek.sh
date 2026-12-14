#!/bin/bash
#SBATCH -p exfab
#SBATCH --gres=gpu:ada6000:1
#SBATCH -N 1 -n 1 -c 16
#SBATCH --mem=64G
#SBATCH -t 6:00:00
#SBATCH -J gellin_fold
#SBATCH -o logs/gellin_fold_%j.out
set -euo pipefail
cd "$GELLIN_DIR"
module load foldseek/10-941cd33
PT=/bigdata/stajichlab/shared/projects/ProteinStructureTools
export HF_HOME=$PT/cache/huggingface HF_HUB_OFFLINE=1
PY=$PT/envs/esmfold-torch28/.pixi/envs/default/bin/python
[ -x "$PY" ] || PY=/bigdata/stajichlab/jstajich/envs/esmfold-torch28/bin/python
$PY $GELLIN_DIR/bin/esmfold_batch_sm89.py \
  --fasta fold_in.fa --out folds --max-len 400 --backend transformers --device cuda
cp ref/6LCI_A.pdb folds/REF_6LCI_A.pdb   # NMR model 1 chain A, MDAA-1 domain, experimental reference
ls folds | head -80
W="${SCRATCH:?}/gellin_fs"; mkdir -p $W
foldseek easy-search folds folds fs_allvall.tsv $W/t1 --exhaustive-search 1 -e 10 --threads 16 \
  --format-output query,target,alntmscore,qtmscore,ttmscore,lddt,fident,alnlen,evalue,bits
foldseek easy-search folds /srv/projects/db/foldseek/pdb fs_pdb.tsv $W/t2 --threads 16 -e 1e-3 \
  --format-output query,target,alntmscore,qtmscore,fident,alnlen,evalue,bits,theader
foldseek easy-search folds /srv/projects/db/foldseek/cath fs_cath.tsv $W/t3 --threads 16 -e 1e-3 \
  --format-output query,target,alntmscore,qtmscore,fident,alnlen,evalue,bits
