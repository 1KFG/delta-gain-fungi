#!/bin/bash
#SBATCH -p exfab
#SBATCH --gres=gpu:ada6000:1
#SBATCH -N 1 -n 1 -c 8
#SBATCH --mem=48G
#SBATCH -t 2:00:00
#SBATCH -J gellin_corrdom
#SBATCH -o corrected_fold/domfold_%j.out
set -euo pipefail
cd "$GELLIN_DIR"
module load foldseek/10-941cd33
PT=/bigdata/stajichlab/shared/projects/ProteinStructureTools
export HF_HOME=$PT/cache/huggingface HF_HUB_OFFLINE=1
PY=$PT/envs/esmfold-torch28/.pixi/envs/default/bin/python
$PY bin/esmfold_batch_sm89.py --fasta corrected_fold/domain_fold_in.fa --out corrected_fold/dom_folds --max-len 200 --backend transformers --device cuda
W="${SCRATCH:?}/corrdom_fs"; mkdir -p $W corrected_fold/targets
FMT=query,target,alntmscore,qtmscore,ttmscore,lddt,fident,alnlen,evalue,bits,qstart,qend,tstart,tend
cp report/folds_pair/Muco_d*.pdb report/folds_pair/Crep_d*.pdb report/ctrl_folds/*.pdb corrected_fold/targets/
foldseek easy-search corrected_fold/dom_folds corrected_fold/targets corrected_fold/dom_fs_vs_gll.tsv $W/t1 --exhaustive-search 1 -e 100 --alignment-type 1 --tmscore-threshold 0 --threads 8 --format-output $FMT
foldseek easy-search corrected_fold/dom_folds /srv/projects/db/foldseek/pdb corrected_fold/dom_fs_vs_pdb.tsv $W/t2 --threads 8 -e 1e-3 --alignment-type 1 --format-output $FMT,theader
# windows against each other (corrected vs BFD vs JGI)
foldseek easy-search corrected_fold/dom_folds corrected_fold/dom_folds corrected_fold/dom_fs_self.tsv $W/t3 --exhaustive-search 1 -e 1000 --alignment-type 1 --tmscore-threshold 0 --threads 8 --format-output $FMT
