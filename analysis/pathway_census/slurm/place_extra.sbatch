#!/bin/bash
# Place extra sequences (for example unverified named-leaf picks) on a finished joint tree, WITHOUT making them tree leaves.
# Each sequence is cut to the domain of the tree HMM where it scores highest (as the candidates), aligned to ref.hmm of the
# run, placed with epa-ng (all placements kept) and assigned with each step clade file of the run.
# Required: PC_ROOT, PC_RUN (the joint run folder with ref_set.trim.afa, clade_members.<S>.tsv), PC_EXTRA_FA, PC_EXTRA_OUT,
#   PC_HMMS (space separated HMM paths, one per step), PC_STEPS (space separated step ids, same order as PC_HMMS).
# No BASH_SOURCE.
#SBATCH -p intel
#SBATCH -c 4
#SBATCH --mem=8G
#SBATCH -t 02:00:00
#SBATCH -J pc_place_extra
#SBATCH -o pc_place_extra_%j.out
set -euo pipefail
: "${PC_ROOT:?}" "${PC_RUN:?}" "${PC_EXTRA_FA:?}" "${PC_EXTRA_OUT:?}" "${PC_HMMS:?}" "${PC_STEPS:?}"
PY=/usr/bin/python3.12
UPO=$PC_ROOT/../enzymes_UPO/upo_place/bin/upo_place.py
export PATH="$HOME/.pixi/bin:$PATH"
set +eu
module load hmmer/3.4
set -eu
PX="pixi exec -c conda-forge -c bioconda -s epa-ng==0.3.8 -s raxml-ng==2.0.4 --"
O=$PC_EXTRA_OUT; mkdir -p $O; W=${SCRATCH:?}/place_extra_$$; mkdir -p $W
$PY $PC_ROOT/bin/screen_outgroups.py --fasta $PC_EXTRA_FA --hmm $PC_HMMS --out $O/screen.tsv
# best HMM per sequence among those it passes (best-domain rule); a sequence that passes none is listed and not placed
$PY - $O/screen.tsv $PC_EXTRA_FA $W $O/hmm_choice.tsv "$PC_HMMS" <<'PYEOF'
import csv, sys
scr, fa, w, outtsv, hmms = sys.argv[1:6]
best = {}
for r in csv.DictReader(open(scr), delimiter="\t"):
    if r["pass_best"] == "True":
        k = r["protein"].split("|")[1] if "|" in r["protein"] else r["protein"]
        s = float(r["best_score"])
        if k not in best or s > best[k][0]:
            best[k] = (s, r["hmm"])
seqs, name = {}, None
for l in open(fa):
    if l.startswith(">"):
        name = l[1:].split()[0]; seqs[name] = []
    else:
        seqs[name].append(l.strip())
with open(outtsv, "w") as fo:
    fo.write("accession\tbest_hmm\tbest_score\n")
    for n in seqs:
        fo.write(f"{n}\t{best[n][1] if n in best else ''}\t{best[n][0] if n in best else ''}\n")
groups = {}
for n in seqs:
    if n in best:
        groups.setdefault(best[n][1], []).append(n)
for h, ns in groups.items():
    tag = h.rsplit("/", 1)[-1].replace(".PROVISIONAL.hmm", "")
    with open(f"{w}/in.{tag}.faa", "w") as fo:
        for n in ns:
            fo.write(f">{n}\n{''.join(seqs[n])}\n")
    print(tag, len(ns))
PYEOF
: > $W/cut_all.faa
for f in $W/in.*.faa; do
  tag=$(basename $f .faa); tag=${tag#in.}
  H=$(for h in $PC_HMMS; do case $h in */$tag.PROVISIONAL.hmm) echo $h;; esac; done)
  $PY $PC_ROOT/bin/cut_leaves_to_domain.py --fasta $f --hmm $H --out-fasta $W/cut.$tag.faa --out-table $O/cut.$tag.tsv
  cat $W/cut.$tag.faa >> $W/cut_all.faa
done
NCOL=$(awk '/^>/{n++; next} n==1{L+=length($0)} END{print L}' $PC_RUN/ref_set.trim.afa)
hmmalign --outformat afa $PC_RUN/ref.hmm $W/cut_all.faa > $W/aln.afa
$PY $UPO match-cols $W/aln.afa --length $NCOL --out $W/q.fa
$PX epa-ng --ref-msa $PC_RUN/ref_set.trim.afa --tree $PC_RUN/ref.raxml.bestTree --query $W/q.fa \
  --model $PC_RUN/ref.raxml.bestModel -w $W --redo -T 4 --filter-acc-lwr 0.999 --filter-max 10000 > $O/epa-ng.log 2>&1
for S in $PC_STEPS; do
  [ -s $PC_RUN/clade_members.$S.tsv ] || { echo "no clade file for $S" >> $O/skipped.txt; continue; }
  $PY $UPO assign $W/epa_result.jplace --clades $PC_RUN/clade_members.$S.tsv --min-lwr 0.5 --max-pendant 1.0 --out $O/assign.$S.tsv
done
echo "place_extra done $(date +%T)"
