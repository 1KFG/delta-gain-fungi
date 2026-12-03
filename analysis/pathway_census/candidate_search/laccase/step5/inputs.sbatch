#!/usr/bin/bash -l
#SBATCH -p intel -c 4 -N 1 -n 1 --mem 8gb --time 01:00:00 -J lac_s5_inputs
#SBATCH --out candidate_search/laccase/logs/s5_inputs.%A.log
# Step 5 tree inputs for laccase_agaricomycotina: decoys (alignable, cut), named non-target members and outgroups (cut).
# Run from analysis/pathway_census. Family sequences: the PF00394 UniProt fetch of 2026-11-24 (curation_scripts/melanin_myco_step5/fetch_family.py).
set -euo pipefail
module load hmmer/3.4 >/dev/null 2>&1 || true
PY=/usr/bin/python3.12
S=laccase_agaricomycotina; P=melanin_laccase
I=results/step5/laccase_inputs; mkdir -p $I/family $I/screen $I/decoys $I/leaves $I/tree
SRC=/bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi_wt_step5b/analysis/pathway_census/results/step5/other_inputs/family
cp $SRC/PF00394.fungal.faa $SRC/PF00394.fungal.tsv $SRC/PF00394.other.faa $SRC/PF00394.other.tsv $SRC/fetch_log.tsv $I/family/
H=results/hmms/$P/$S.PROVISIONAL.hmm
FLOOR=$(awk -F'\t' -v s=$S '$1==s{print $2}' results/step2/$P/min_scores.PROVISIONAL.tsv)
cat $I/family/PF00394.fungal.faa $I/family/PF00394.other.faa > $I/screen/family.faa
$PY bin/screen_outgroups.py --fasta $I/screen/family.faa --hmm $H --out $I/screen/family_screen.tsv
$PY bin/filter_decoys_for_tree.py --decoys refs/$P/decoys/$S.faa --hmm $H --min-score 10 --coverage-mode best \
  --out-fasta $I/decoys/best.faa --out-table $I/decoys/best.tsv
# exclusions: every reference and decoy accession; gene tokens of the references; EC of the references (the same enzyme of another species is not a non-target leaf)
IDS=$(grep -h '>' refs/$P/$S.faa refs/$P/decoys/$S.faa | sed 's/^>//' | awk '{print $1}' | paste -sd,)
GENES=LAC1,LAC2,LCC1,LCC2,LCC3-1,POX1,POX2,LAC,lcc1,CNAG_03464,CNAG_03465,CNBG3550,FOMPIDRAFT_45001,FOMPIDRAFT_51906
$PY bin/select_family_leaves.py --screen $I/screen/family_screen.tsv \
  --meta $I/family/PF00394.fungal.tsv $I/family/PF00394.other.tsv --fasta $I/family/PF00394.fungal.faa $I/family/PF00394.other.faa \
  --hmm $S --mode best --max-score $FLOOR --exclude-gene "$GENES" --exclude-ids "$IDS" --exclude-ec 1.10.3.2 \
  --n-named 10 --n-outgroup 6 --out-named $I/leaves/named.faa --out-outgroups $I/leaves/outgroups.faa \
  --out-provenance $I/leaves/leaves_provenance.tsv --out-exclusions $I/leaves/exclusions.tsv
ids() { grep '>' "$1" | sed 's/^>//' | awk '{print $1}'; }
T=$I/tree
$PY bin/cut_leaves_to_domain.py --fasta $I/decoys/best.faa --hmm $H --out-fasta $T/decoys.faa --out-table $T/decoys_cut.tsv | tail -1
$PY bin/cut_leaves_to_domain.py --fasta $I/leaves/named.faa --hmm $H --out-fasta $T/members.faa --out-table $T/members_cut.tsv | tail -1
$PY bin/cut_leaves_to_domain.py --fasta $I/leaves/outgroups.faa --hmm $H --out-fasta $T/outgroups.faa --out-table $T/outgroups_cut.tsv | tail -1
echo "decoys $(grep -c '>' $T/decoys.faa) members $(grep -c '>' $T/members.faa) outgroups $(grep -c '>' $T/outgroups.faa)"
echo "floor $FLOOR"
