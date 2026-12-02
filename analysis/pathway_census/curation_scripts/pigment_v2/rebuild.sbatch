#!/bin/bash
# Rebuild one single-step tree from the FIXED extraction (domains.faa given), 2026-11-28. Same method as the original run of that tree:
# mmseqs2 easy-cluster (--min-seq-id PC_MIN_SEQ_ID, -c 0.8, cov-mode 0), stratified reps (cap PC_MAX_REPS, seed 1), make-refset, mafft --auto, clipkit smart-gap,
# raxml-ng LG+G4 pars{2} seed 1, clades (PC_CLADES=v1: step5_place.py clades; multi: step5_multi_ref_clades.py).
# Env: PC_ROOT PC_PATHWAY PC_STEP PC_OUT PC_DOMAINS PC_CLADES PC_MIN_SEQ_ID PC_MAX_REPS PC_REFS_FA PC_DECOYS_FA [PC_MEMBERS_FA PC_OUTGROUP_FA PC_OUTGROUP_ROLE]. No tree outgroup is added.
#SBATCH -p intel
#SBATCH -t 12:00:00
#SBATCH -o rebuild_%j.out
set -euo pipefail
: "${PC_ROOT:?}" "${PC_PATHWAY:?}" "${PC_STEP:?}" "${PC_OUT:?}" "${PC_DOMAINS:?}" "${PC_CLADES:?}" "${PC_REFS_FA:?}" "${PC_DECOYS_FA:?}"
OUT=$PC_OUT; mkdir -p $OUT
PY=/usr/bin/python3.12; TOOL=$PC_ROOT/bin/step5_place.py
export PATH="$HOME/.pixi/bin:$PATH"
set +eu; module load samtools/1.19.2; module load mmseqs2/17-b804f; module load mafft/7.505; module load clipkit/1.3.0; module load hmmer/3.4; set -eu
command -v clipkit > /dev/null || export PATH=/opt/linux/rocky/8.x/x86_64/pkgs/clipkit/1.3.0/bin:$PATH
for t in mmseqs mafft clipkit hmmbuild zstd pixi; do command -v $t > /dev/null || { echo "tool not found: $t" >&2; exit 1; }; done
PX="pixi exec -c conda-forge -c bioconda -s epa-ng==0.3.8 -s raxml-ng==2.0.4 --"
W="${SCRATCH:?SCRATCH not set}/rebuild_$(basename $OUT)"; mkdir -p "$W"
CPUS=${SLURM_CPUS_PER_TASK:-4}
cp $PC_DOMAINS $OUT/domains.faa
[ -n "${PC_COORDS:-}" ] && cp $PC_COORDS $OUT/domain_coords.tsv
mmseqs easy-cluster $OUT/domains.faa $W/clu $W/tmp --min-seq-id ${PC_MIN_SEQ_ID:-0.5} -c 0.8 --cov-mode 0 --threads $CPUS
cp $W/clu_cluster.tsv $OUT/clusters.tsv; mmseqs version > $OUT/mmseqs.version; zstd -qf -T0 $OUT/clusters.tsv
$PY $TOOL select-reps --clusters $OUT/clusters.tsv.zst --genomes $PC_ROOT/results/genomes.tsv.zst --max-reps ${PC_MAX_REPS:-300} --seed 1 \
  --out-ids $OUT/rep_ids.txt --out-report $OUT/reps_by_phylum.tsv --out-json $OUT/reps_summary.json
$PY - $OUT/domains.faa $OUT/rep_ids.txt $OUT/reps.faa <<'PYEOF'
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
OG=${PC_OUTGROUP_FA:-}
$PY $TOOL make-refset --refs $PC_REFS_FA --decoys $PC_DECOYS_FA ${PC_MEMBERS_FA:+--members $PC_MEMBERS_FA} ${OG:+--outgroups $OG} --reps $OUT/reps.faa --out $OUT/ref_set.faa
mafft --auto --thread $CPUS $OUT/ref_set.faa > $OUT/ref_set.aln.faa 2> $OUT/mafft.log
mafft --version 2> $OUT/mafft.version || true
clipkit $OUT/ref_set.aln.faa -m smart-gap -o $OUT/ref_set.trim.afa > $OUT/clipkit.log 2>&1
clipkit --version > $OUT/clipkit.version 2>&1 || true
$PX raxml-ng --check --msa $OUT/ref_set.trim.afa --model LG+G4 --prefix $W/chk --redo > $OUT/raxml_check.log 2>&1 || true
$PX raxml-ng --msa $OUT/ref_set.trim.afa --model LG+G4 --prefix $OUT/ref --threads ${PC_RAXML_THREADS:-4} --seed 1 --tree 'pars{2}' --redo > $OUT/raxml.log 2>&1
rm -f $OUT/ref.raxml.startTree $OUT/ref.raxml.rba $OUT/ref.raxml.reduced.phy
set +e
if [ "$PC_CLADES" = v1 ]; then
  $PY $TOOL clades --tree $OUT/ref.raxml.bestTree --refs $PC_REFS_FA --decoys $PC_DECOYS_FA ${OG:+--outgroup $OG} ${PC_MEMBERS_FA:+--members-fa $PC_MEMBERS_FA} \
    ${PC_OUTGROUP_ROLE:+--outgroup-role $PC_OUTGROUP_ROLE} --reps $OUT/rep_ids.txt --step $PC_STEP --out-dir $OUT
else
  $PY $PC_ROOT/bin/step5_multi_ref_clades.py --tree $OUT/ref.raxml.bestTree --refs $PC_REFS_FA --decoys $PC_DECOYS_FA ${OG:+--outgroup $OG} ${PC_MEMBERS_FA:+--members-fa $PC_MEMBERS_FA} \
    --outgroup-role ${PC_OUTGROUP_ROLE:-tree_outgroup} --reps $OUT/rep_ids.txt --step $PC_STEP --out-dir $OUT
fi
rc=$?
set -e
echo "rebuild done rc=$rc $(date +%T)"
exit $rc
