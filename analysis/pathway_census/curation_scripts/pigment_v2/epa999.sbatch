#!/bin/bash
# Re-place the domains of an EXISTING tree with epa-ng --filter-acc-lwr 0.999 --filter-max 10000 (2026-11-28). No tree rebuild.
# Env: PC_ROOT PC_SRC (old run folder, read only) PC_OUT (new folder) PC_PATHWAY PC_STEP ; optional PC_EPA_ARGS (default new settings; "none" = epa-ng defaults, used for the reproduction check)
# The old candidates_step.tsv is copied (the same candidate rows as the old run). assign: --min-lwr 0.5 --max-pendant 1.0 ; assign_steps --min-support 0.5.
#SBATCH -p intel
#SBATCH -t 4:00:00
#SBATCH -o epa999_%j.out
set -euo pipefail
: "${PC_ROOT:?}" "${PC_SRC:?}" "${PC_OUT:?}" "${PC_PATHWAY:?}" "${PC_STEP:?}"
EPA=${PC_EPA_ARGS:---filter-acc-lwr 0.999 --filter-max 10000}; [ "$EPA" = none ] && EPA=""
OUT=$PC_OUT; mkdir -p $OUT
for f in ref_set.trim.afa ref.raxml.bestTree ref.raxml.bestModel clade_members.tsv domains.faa candidates_step.tsv; do cp $PC_SRC/$f $OUT/; done
PY=/usr/bin/python3.12; TOOL=$PC_ROOT/bin/step5_place.py; UPO=$PC_ROOT/../enzymes_UPO/upo_place/bin/upo_place.py
export PATH="$HOME/.pixi/bin:$PATH"
set +eu; module load hmmer/3.4; set -eu
PX="pixi exec -c conda-forge -c bioconda -s epa-ng==0.3.8 -s raxml-ng==2.0.4 --"
W="${SCRATCH:?SCRATCH not set}/epa999_$(basename $OUT)"; mkdir -p "$W"
CPUS=${SLURM_CPUS_PER_TASK:-4}
NCOL=$(awk '/^>/{n++; next} n==1{L+=length($0)} END{print L}' $OUT/ref_set.trim.afa)
hmmbuild --symfrac 0 --informat afa -n ${PC_STEP}_ref $OUT/ref.hmm $OUT/ref_set.trim.afa > $OUT/hmmbuild.log
LEN=$(awk '$1=="LENG"{print $2}' $OUT/ref.hmm)
[ "$LEN" = "$NCOL" ] || { echo "ref.hmm $LEN vs MSA $NCOL" >&2; exit 1; }
rm -rf $W/parts; mkdir -p $W/parts; : > $OUT/hmmalign.log
awk -v n=$CPUS -v d=$W/parts '/^>/{i++} {print > (d "/part" (i % n) ".faa")}' $OUT/domains.faa
ls $W/parts/part*.faa | xargs -P $CPUS -I{} sh -c 'hmmalign --outformat afa '$OUT'/ref.hmm {} > {}.aln 2>> '$OUT'/hmmalign.log'
cat $W/parts/part*.faa.aln > $W/aln.afa
[ "$(grep -c '^>' $W/aln.afa)" = "$(grep -c '^>' $OUT/domains.faa)" ] || { echo "hmmalign parts lost sequences" >&2; exit 1; }
$PY $UPO match-cols $W/aln.afa --length $NCOL --out $W/q.fa
$PX epa-ng --ref-msa $OUT/ref_set.trim.afa --tree $OUT/ref.raxml.bestTree --query $W/q.fa \
  --model $OUT/ref.raxml.bestModel -w $W --redo -T $CPUS $EPA > $OUT/epa-ng.log 2>&1
echo "epa args: [$EPA]" > $OUT/epa_args.txt
$PY $UPO assign $W/epa_result.jplace --clades $OUT/clade_members.tsv --min-lwr 0.5 --max-pendant 1.0 --out $OUT/assign.tsv
gzip -c $W/epa_result.jplace > $OUT/epa_result.jplace.gz
$PY $TOOL placements --assign $OUT/assign.tsv --step $PC_STEP --out $OUT/placements.tsv --out-detail $OUT/placements_detail.tsv
$PY $PC_ROOT/bin/assign_steps.py --pathway $PC_ROOT/pathways/$PC_PATHWAY.yaml --candidates $OUT/candidates_step.tsv \
  --placements $OUT/placements.tsv --min-support 0.5 --out $OUT/assigned.tsv --provisional
$PY $TOOL summarize --out-dir $OUT --assigned $OUT/assigned.PROVISIONAL.tsv --out $OUT/SUMMARY.tsv
echo "epa999 done $(date +%T)"
