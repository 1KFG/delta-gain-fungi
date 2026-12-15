#!/bin/bash
#SBATCH -p exfab
#SBATCH --gres=gpu:ada6000:1
#SBATCH -N 1 -n 1 -c 8
#SBATCH --mem=48G
#SBATCH -t 2:00:00
#SBATCH -J gellin_gap
#SBATCH -o gap_scan/gap_fold_%j.out
set -euo pipefail
cd "$GELLIN_DIR"
module load foldseek/10-941cd33
PT=/bigdata/stajichlab/shared/projects/ProteinStructureTools
export HF_HOME=$PT/cache/huggingface HF_HUB_OFFLINE=1
PY=$PT/envs/esmfold-torch28/.pixi/envs/default/bin/python
$PY bin/esmfold_batch_sm89.py --fasta gap_scan/gap_fold_in.fa --out gap_scan/folds --max-len 400 --backend transformers --device cuda
W="${SCRATCH:?}/gap_fs"; mkdir -p $W
FMT=query,target,alntmscore,qtmscore,ttmscore,lddt,fident,alnlen,evalue,bits,qstart,qend,tstart,tend
# targets: the Gll domains of both proteins (report/allfolds has Muco_d*, Crep_d*, controls)
mkdir -p gap_scan/gll_targets; cp report/folds_pair/Muco_d*.pdb report/folds_pair/Crep_d*.pdb report/ctrl_folds/*.pdb gap_scan/gll_targets/
foldseek easy-search gap_scan/folds gap_scan/gll_targets gap_scan/fs_vs_gll.tsv $W/t1 --exhaustive-search 1 -e 100 --alignment-type 1 --tmscore-threshold 0 --threads 8 --format-output $FMT
foldseek easy-search gap_scan/folds /srv/projects/db/foldseek/pdb gap_scan/fs_vs_pdb.tsv $W/t2 --threads 8 -e 1e-3 --alignment-type 1 --format-output $FMT,theader
foldseek easy-search gap_scan/folds /srv/projects/db/foldseek/cath gap_scan/fs_vs_cath.tsv $W/t3 --threads 8 -e 1e-3 --alignment-type 1 --format-output $FMT
