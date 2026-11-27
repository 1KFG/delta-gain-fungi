#!/bin/bash
# Place already-cut domains (domains.faa of a step5_place.py extract) on an EXISTING reference tree (its files are copied into PC_RUN; the
# tree is not rebuilt), assign with one clade file, write a per-protein call table. epa-ng with all placements.
# Required: PC_ROOT, PC_RUN (folder with ref_set.trim.afa, ref.raxml.bestTree, ref.raxml.bestModel, clade_members.<PC_LABEL>.tsv, domains.faa), PC_LABEL.
# No BASH_SOURCE. Used for ferroxidase_fet3 on the melanin multicopper oxidase tree (read-only copy of the melanin files).
#SBATCH -p intel
#SBATCH -c 8
#SBATCH --mem=16G
#SBATCH -t 08:00:00
#SBATCH -J pc_place_existing
#SBATCH -o pc_place_existing_%j.out
set -euo pipefail
: "${PC_ROOT:?}" "${PC_RUN:?}" "${PC_LABEL:?}"
PY=/usr/bin/python3.12
UPO=$PC_ROOT/../enzymes_UPO/upo_place/bin/upo_place.py
export PATH="$HOME/.pixi/bin:$PATH"
set +eu; module load hmmer/3.4; set -eu
PX="pixi exec -c conda-forge -c bioconda -s epa-ng==0.3.8 -s raxml-ng==2.0.4 --"
O=$PC_RUN; W=${SCRATCH:?}/place_existing_$$; mkdir -p $W/parts; CPUS=${SLURM_CPUS_PER_TASK:-8}
NCOL=$(awk '/^>/{n++; next} n==1{L+=length($0)} END{print L}' $O/ref_set.trim.afa)
hmmbuild --symfrac 0 --informat afa -n ref $O/ref.hmm $O/ref_set.trim.afa > $O/hmmbuild.log
[ "$(awk '$1=="LENG"{print $2}' $O/ref.hmm)" = "$NCOL" ] || { echo "ref.hmm length differs from the alignment" >&2; exit 1; }
awk -v n=$CPUS -v d=$W/parts '/^>/{i++} {print > (d "/part" (i % n) ".faa")}' $O/domains.faa
ls $W/parts/part*.faa | xargs -P $CPUS -I{} sh -c 'hmmalign --outformat afa '$O'/ref.hmm {} > {}.aln 2>> '$O'/hmmalign.log'
cat $W/parts/part*.faa.aln > $W/aln.afa
[ "$(grep -c '^>' $W/aln.afa)" = "$(grep -c '^>' $O/domains.faa)" ] || { echo "hmmalign lost sequences" >&2; exit 1; }
$PY $UPO match-cols $W/aln.afa --length $NCOL --out $W/q.fa
# epa-ng stops on a query with fewer than 5 non-gap sites (epa-ng aborts on one with 1); drop such queries and list them (they are not placed)
$PY - $W/q.fa $W/q2.fa $O/no_site_queries.txt <<'PYEOF'
import sys
name=None; seq=[]; out=open(sys.argv[2],"w"); bad=open(sys.argv[3],"w")
def flush():
    if name is None: return
    s="".join(seq)
    if len(s) - s.count("-") - s.count(".") >= 5: out.write(f">{name}\n{s}\n")
    else: bad.write(name+"\n")
for l in open(sys.argv[1]):
    if l.startswith(">"): flush(); name=l[1:].split()[0]; seq=[]
    else: seq.append(l.strip())
flush()
PYEOF
mv $W/q2.fa $W/q.fa
$PX epa-ng --ref-msa $O/ref_set.trim.afa --tree $O/ref.raxml.bestTree --query $W/q.fa --model $O/ref.raxml.bestModel -w $W --redo -T $CPUS \
  --filter-acc-lwr 0.999 --filter-max 10000 > $O/epa-ng.log 2>&1
gzip -c $W/epa_result.jplace > $O/epa_result.jplace.gz
$PY $UPO assign $W/epa_result.jplace --clades $O/clade_members.$PC_LABEL.tsv --min-lwr 0.5 --max-pendant 1.0 --out $O/assign.$PC_LABEL.tsv
echo "place_on_existing_tree done $(date +%T)"
