#!/bin/bash
#SBATCH -p exfab
#SBATCH --gres=gpu:ada6000:1
#SBATCH -N 1 -n 1 -c 16
#SBATCH --mem=64G
#SBATCH -t 4:00:00
#SBATCH -J gellin_pair
#SBATCH -o logs/gellin_pair_%j.out
set -euo pipefail
cd "$REPORT_DIR"
module load foldseek/10-941cd33
PT=/bigdata/stajichlab/shared/projects/ProteinStructureTools
export HF_HOME=$PT/cache/huggingface HF_HUB_OFFLINE=1
PY=$PT/envs/esmfold-torch28/.pixi/envs/default/bin/python
$PY $GELLIN_DIR/bin/esmfold_batch_sm89.py --fasta pair_fold_in.fa --out folds_pair --max-len 400 --backend transformers --device cuda
mkdir -p allfolds; cp folds_pair/*.pdb allfolds/; cp ctrl_folds/*.pdb allfolds/
W="${SCRATCH:?}/gellin_pair_fs"; mkdir -p $W
FMT=query,target,alntmscore,qtmscore,ttmscore,lddt,fident,alnlen,evalue,bits,qstart,qend,tstart,tend
foldseek easy-search allfolds allfolds fs_pair_allvall.tsv $W/t1 --exhaustive-search 1 -e 100 --alignment-type 1 --tmscore-threshold 0 --threads 16 --format-output $FMT
foldseek easy-search folds_pair /srv/projects/db/foldseek/pdb fs_pair_pdb.tsv $W/t2 --threads 16 -e 1e-3 --alignment-type 1 --format-output $FMT,theader
foldseek easy-search folds_pair /srv/projects/db/foldseek/cath fs_pair_cath.tsv $W/t3 --threads 16 -e 1e-3 --alignment-type 1 --format-output $FMT
