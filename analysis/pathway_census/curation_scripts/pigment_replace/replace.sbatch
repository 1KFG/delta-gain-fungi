#!/bin/bash
# RECORD: run with the older extract interface (--searched, --alias, --newer-than; seqdb fallback for genomes rewritten after the search). After the merge of main (PR #34) extract reads the protein file the search used via --proteins-manifest/--aliases (PC_MANIFEST, PC_ALIASES; see results/manifests/chunk_manifest.size1000.tsv.zst); --newer-than was not carried over. Re-running this script needs that change.
# Re-extract (fixed extraction: protein file of the search) and re-place on the EXISTING tree (2026-11-27). No tree rebuild.
# Env: PC_ROOT PC_TREE PC_PATHWAY PC_STEP PC_SEARCH (results/search/<name>) ; PC_CTRL=1 keeps the old domains (control: new epa-ng settings only).
# epa-ng: --filter-acc-lwr 0.999 --filter-max 10000. assign: --min-lwr 0.5 --max-pendant 1.0 ; assign_steps --min-support 0.5 (same as the original runs).
#SBATCH -p intel
#SBATCH -t 6:00:00
#SBATCH -o pigment_replace_%j.out
set -euo pipefail
: "${PC_ROOT:?}" "${PC_TREE:?}" "${PC_PATHWAY:?}" "${PC_STEP:?}" "${PC_SEARCH:?}"
SFX=""; [ "${PC_CTRL:-0}" = 1 ] && SFX=_ctrl
OUT=$PC_ROOT/results/step5/pigment_replace/$PC_TREE$SFX
CAND=$PC_ROOT/results/search/$PC_SEARCH
PY=/usr/bin/python3.12; TOOL=$PC_ROOT/bin/step5_place.py; UPO=$PC_ROOT/../enzymes_UPO/upo_place/bin/upo_place.py
export PATH="$HOME/.pixi/bin:$PATH"
set +eu; module load hmmer/3.4; module load samtools/1.19.2; set -eu
PX="pixi exec -c conda-forge -c bioconda -s epa-ng==0.3.8 -s raxml-ng==2.0.4 --"
W="${SCRATCH:?SCRATCH not set}/pigment_$(basename $OUT)"; mkdir -p "$W"
CPUS=${SLURM_CPUS_PER_TASK:-8}
if [ "${PC_CTRL:-0}" != 1 ] && [ "${PC_SKIP_EXTRACT:-0}" != 1 ]; then
  $PY $TOOL extract --candidates $CAND/candidates.chunk*.PROVISIONAL.tsv.zst --step $PC_STEP --seqdb /bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/seqdb ${PC_SEARCH_START:+--newer-than $PC_SEARCH_START} \
    --searched $CAND/searched.chunk*.tsv --alias $PC_ROOT/prefix_aliases.tsv \
    --out-fasta $OUT/domains.faa --out-coords $OUT/domain_coords.tsv --out-fail $OUT/extract_failures.tsv \
    --out-json $OUT/extract_summary.json --workers $CPUS
  cat $OUT/extract_summary.json
fi
NCOL=$(awk '/^>/{n++; next} n==1{L+=length($0)} END{print L}' $OUT/ref_set.trim.afa)
hmmbuild --symfrac 0 --informat afa -n ${PC_STEP}_ref $OUT/ref.hmm $OUT/ref_set.trim.afa > $OUT/hmmbuild.log
LEN=$(awk '$1=="LENG"{print $2}' $OUT/ref.hmm)
[ "$LEN" = "$NCOL" ] || { echo "ref.hmm $LEN vs MSA $NCOL" >&2; exit 1; }
if [ "${PC_PARALLEL:-0}" = 1 ]; then
  # hmmalign is single-threaded: align CPUS parts in parallel against the same HMM (as slurm/step5_place_parallel.sbatch)
  rm -rf $W/parts; mkdir -p $W/parts; : > $OUT/hmmalign.log
  awk -v n=$CPUS -v d=$W/parts '/^>/{i++} {print > (d "/part" (i % n) ".faa")}' $OUT/domains.faa
  ls $W/parts/part*.faa | xargs -P $CPUS -I{} sh -c 'hmmalign --outformat afa '$OUT'/ref.hmm {} > {}.aln 2>> '$OUT'/hmmalign.log'
  cat $W/parts/part*.faa.aln > $W/aln.afa
  [ "$(grep -c '^>' $W/aln.afa)" = "$(grep -c '^>' $OUT/domains.faa)" ] || { echo "hmmalign parts lost sequences" >&2; exit 1; }
else
  hmmalign --outformat afa $OUT/ref.hmm $OUT/domains.faa > $W/aln.afa 2> $OUT/hmmalign.log
fi
$PY $UPO match-cols $W/aln.afa --length $NCOL --out $W/q.fa
$PX epa-ng --ref-msa $OUT/ref_set.trim.afa --tree $OUT/ref.raxml.bestTree --query $W/q.fa \
  --model $OUT/ref.raxml.bestModel -w $W --redo -T $CPUS --filter-acc-lwr 0.999 --filter-max 10000 > $OUT/epa-ng.log 2>&1
$PY $UPO assign $W/epa_result.jplace --clades $OUT/clade_members.tsv --min-lwr 0.5 --max-pendant 1.0 --out $OUT/assign.tsv
gzip -c $W/epa_result.jplace > $OUT/epa_result.jplace.gz
$PY $TOOL placements --assign $OUT/assign.tsv --step $PC_STEP --out $OUT/placements.tsv --out-detail $OUT/placements_detail.tsv
# candidates of this step from the search the tree used (the same table as the extraction)
$PY - "$CAND" $PC_STEP $OUT/candidates_step.tsv <<'PYEOF'
import glob, subprocess, sys
d, step, out = sys.argv[1:4]
first = True
with open(out, "w") as fo:
    for p in sorted(glob.glob(f"{d}/candidates.chunk*.PROVISIONAL.tsv.zst")):
        txt = subprocess.run(["zstd", "-dc", p], check=True, capture_output=True).stdout.decode().splitlines()
        hdr = [l for l in txt if not l.startswith("#")][0]
        if first:
            fo.write(hdr + "\n"); first = False
        fo.writelines(l + "\n" for l in txt if not l.startswith("#") and l != hdr and l.split("\t")[-1] == step)
PYEOF
$PY $PC_ROOT/bin/assign_steps.py --pathway $PC_ROOT/pathways/$PC_PATHWAY.yaml --candidates $OUT/candidates_step.tsv \
  --placements $OUT/placements.tsv --min-support 0.5 --out $OUT/assigned.tsv --provisional
$PY $TOOL summarize --out-dir $OUT --assigned $OUT/assigned.PROVISIONAL.tsv --out $OUT/SUMMARY.tsv
echo "pigment_replace done $(date +%T)"
