#!/bin/bash
#SBATCH -p short
#SBATCH -N 1 -n 1 -c 8
#SBATCH --mem=16G
#SBATCH -t 1:00:00
#SBATCH -J foldmason
#SBATCH -o /bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi/analysis/gellin_structure/foldmason/fm_%j.out
set -euo pipefail
cd /bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi/analysis/gellin_structure/foldmason
T="${SCRATCH:?}/fm_tmp"; mkdir -p $T
FM="pixi exec -c conda-forge -c bioconda -s foldmason foldmason"
$FM easy-msa in fm $T --report-mode 1 --threads 8
ls -l
