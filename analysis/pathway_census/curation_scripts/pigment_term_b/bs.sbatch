#!/bin/bash
# NNI bootstrap replicates on the STORED alignment of one tree group (term (b), 2026-11-29). PROVISIONAL.
# Array task k makes PC_BS_PER_TASK replicates (raxml-ng 2.0.4 --bootstrap --opt-topology nni, LG+G4, seed PC_BS_SEED_BASE+k, as pigment_v2 old-tree runs).
# Required env: PC_GROUP (folder in results/step5/pigment_term_b), PC_BS_PER_TASK, PC_ROOT (analysis/pathway_census). Optional: PC_BS_SEED_BASE (4000). 1 CPU.
# Works in $SCRATCH (node-local), copies results to $PC_ROOT/results/step5/pigment_term_b/<group>/bootstrap_nni/. No BASH_SOURCE.
#SBATCH -p intel
#SBATCH -c 1
#SBATCH --mem=3G
#SBATCH -t 08:00:00
#SBATCH -J tb
#SBATCH -o /dev/null
set -euo pipefail
: "${PC_GROUP:?}" "${PC_BS_PER_TASK:?}" "${PC_ROOT:?}" "${SCRATCH:?}"
TASK=${SLURM_ARRAY_TASK_ID:?run as an array job}
export PATH="$HOME/.pixi/bin:$PATH"
G=$PC_ROOT/results/step5/pigment_term_b/$PC_GROUP
BD=$G/bootstrap_nni; mkdir -p $BD
W=$SCRATCH/tb_${PC_GROUP}_$TASK; mkdir -p $W
SEED=$(( ${PC_BS_SEED_BASE:-4000} + TASK ))
T0=$(date +%s)
pixi exec -c conda-forge -c bioconda -s raxml-ng==2.0.4 -- raxml-ng --bootstrap --msa $G/ref_set.trim.afa --model LG+G4 --prefix $W/bs_$TASK \
  --bs-trees $PC_BS_PER_TASK --opt-topology nni --seed $SEED --threads 1 --redo > $W/bs_$TASK.stdout 2>&1
T1=$(date +%s)
N=$(wc -l < $W/bs_$TASK.raxml.bootstraps)
echo "task $TASK seed $SEED replicates $N seconds $((T1 - T0)) threads 1" > $W/bs_$TASK.time
zstd -q -f $W/bs_$TASK.stdout -o $BD/bs_$TASK.stdout.zst
cp $W/bs_$TASK.raxml.bootstraps $W/bs_$TASK.time $BD/
rm -rf $W
