#!/bin/bash
# DNA repair joint tree, stage B (PROVISIONAL, 2026-11-27): cluster, step-stratified representatives, alignment, trim, ML tree, clades.
# Needs domains.faa from slurm/extract_only.sbatch (stage A) and dr_inputs.py. No outgroup, no decoys, no named leaves (owner answers).
# Required env: PC_ROOT (analysis/pathway_census), PC_TREE, PC_CAP (representative cap). Optional: PC_MIN_SEQ_ID (0.5), PC_GAP (0.9), PC_RAXML_THREADS (4).
#SBATCH -p intel
#SBATCH -c 4
#SBATCH --mem=24G
#SBATCH -t 24:00:00
#SBATCH -J dr_prepare
#SBATCH -o dr_prepare_%j.out
set -euo pipefail
: "${PC_ROOT:?}" "${PC_TREE:?}" "${PC_CAP:?}"
T=$PC_TREE; PY=/usr/bin/python3.12
OUT=$PC_ROOT/results/step5/${DR_RESDIR:-dna_repair}/$T; I=$PC_ROOT/results/step5/dna_repair/inputs_$T
SC=$PC_ROOT/results/search/dr_$T/pks_scores.tsv
CPUS=${SLURM_CPUS_PER_TASK:-4}
export PATH="$HOME/.pixi/bin:$PATH"
set +eu
module load mmseqs2/17-b804f; module load mafft/7.505; module load clipkit/1.3.0; module load hmmer/3.4; module load zstd
set -eu
command -v clipkit > /dev/null || export PATH=/opt/linux/rocky/8.x/x86_64/pkgs/clipkit/1.3.0/bin:$PATH
PX="pixi exec -c conda-forge -c bioconda -s epa-ng==0.3.8 -s raxml-ng==2.0.4 --"
W="${SCRATCH:?}/dr_prep_$T"; mkdir -p $W $OUT; cd $OUT
T0=$(date +%s)
[ -s domains.faa ] || { echo "domains.faa missing: run extract_only first" >&2; exit 1; }
# cluster
if [ ! -s clusters.tsv.zst ]; then
  mmseqs easy-cluster domains.faa $W/clu $W/tmp --min-seq-id ${PC_MIN_SEQ_ID:-0.5} -c 0.8 --cov-mode 0 --threads $CPUS > mmseqs.log 2>&1
  cp $W/clu_cluster.tsv clusters.tsv; mmseqs version > mmseqs.version; zstd -qf -T0 clusters.tsv
fi
T1=$(date +%s)
# step-stratified representatives (water-filling over the best step of the cluster representative)
$PY $PC_ROOT/curation_scripts/dna_repair_placement/stratified_reps.py --clusters clusters.tsv.zst --scores $SC \
  --genomes $PC_ROOT/results/manifests/genomes.tsv.zst --max-reps $PC_CAP --out-ids rep_ids.txt --out-json reps_summary.json \
  --out-report reps_by_phylum.tsv --step5-place $PC_ROOT/bin/step5_place.py > stratified_reps.out
$PY - domains.faa rep_ids.txt reps.faa <<'PYEOF'
import sys
ids = {l.strip() for l in open(sys.argv[2]) if l.strip()}
keep = False
with open(sys.argv[1]) as fi, open(sys.argv[3], "w") as fo:
    for line in fi:
        if line.startswith(">"):
            keep = line[1:].split()[0] in ids
        if keep:
            fo.write(line)
PYEOF
$PY $PC_ROOT/bin/step5_place.py make-refset --refs $I/refs_all.faa --decoys $I/decoys_all.faa --reps reps.faa --out ref_set.faa
mafft --auto --thread $CPUS ref_set.faa > ref_set.aln.faa 2> mafft.log
mafft --version 2> mafft.version || true
T2=$(date +%s)
clipkit ref_set.aln.faa -m gappy -g ${PC_GAP:-0.9} -o ref_set.trim.afa > clipkit.log 2>&1
clipkit --version > clipkit.version 2>&1 || true
NL=$(grep -c '^>' ref_set.trim.afa); NC=$(awk '/^>/{n++; next} n==1{L+=length($0)} END{print L}' ref_set.trim.afa)
echo "leaves $NL trimmed_columns $NC"
$PX raxml-ng --msa ref_set.trim.afa --model LG+G4 --prefix ref --seed 1 --tree 'pars{2}' --threads ${PC_RAXML_THREADS:-4} --workers ${PC_RAXML_WORKERS:-2} --redo > raxml.log 2>&1
rm -f ref.raxml.startTree ref.raxml.rba ref.raxml.reduced.phy
T3=$(date +%s)
REFARGS=""; for f in $I/refs_*.faa; do b=$(basename $f .faa); [ "$b" = refs_all ] && continue; REFARGS="$REFARGS ${b#refs_}=$f"; done
set +e
$PY $PC_ROOT/bin/step5_joint.py clades --decoy-scope union --decoys $I/decoys_all.faa --tree ref.raxml.bestTree --refs $REFARGS --reps rep_ids.txt --joint-id $T --out-dir $OUT
rc=$?
set -e
T4=$(date +%s)
echo "timing_s cluster $((T1-T0)) reps_mafft $((T2-T1)) trim_raxml $((T3-T2)) clades $((T4-T3)) total $((T4-T0))" | tee prepare_timing.txt
echo "dr_prepare done rc=$rc"
exit $rc
