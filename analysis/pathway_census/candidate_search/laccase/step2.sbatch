#!/usr/bin/bash -l
#SBATCH -p intel -c 4 -N 1 -n 1 --mem 8gb --time 01:00:00 -J lac_step2
#SBATCH --out candidate_search/laccase/logs/step2.%A.log
# Step 2 for the melanin_laccase definition: step HMM, leave-one-out scores of the references, decoy scores, min_score by the owner rule.
# Run from analysis/pathway_census. No BASH_SOURCE.
set -euo pipefail
module load hmmer mafft >/dev/null 2>&1 || module load hmmer/3.4 mafft/7.505
PY=/usr/bin/python3.12
P=pathways/melanin_laccase.yaml
$PY bin/build_step_hmms.py --pathway $P --refs-dir refs/melanin_laccase --out-dir results/hmms/melanin_laccase --provisional
$PY bin/score_refs_decoys.py --refs-dir refs/melanin_laccase --hmm-dir results/hmms/melanin_laccase \
    --out-dir results/step2/melanin_laccase --tag PROVISIONAL --cpus 4
ls results/step2/melanin_laccase
$PY bin/make_min_scores.py --step-scores results/step2/melanin_laccase/step_scores.PROVISIONAL.tsv --out results/step2/melanin_laccase/min_scores.PROVISIONAL.tsv
cat results/step2/melanin_laccase/min_scores.PROVISIONAL.tsv
