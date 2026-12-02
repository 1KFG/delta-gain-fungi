#!/bin/bash
#SBATCH -p intel
#SBATCH -c 4
#SBATCH --mem=16G
#SBATCH -t 12:00:00
#SBATCH -J pks_ks_tree
#SBATCH -o pks_ks_tree_%j.out
# Reference set (refs, decoys, named, outgroups, representatives; all cut to KS+KS_C), mafft, clipkit, raxml-ng ML tree, clades.
# Needs PC_ROOT (exported). No BASH_SOURCE.
set -euo pipefail
: "${PC_ROOT:?}" "${SCRATCH:?}"
PY=/usr/bin/python3.12
R=$PC_ROOT/results/step5/melanin_dhn/pks_joint_id0.8; D=$PC_ROOT/results/step5/melanin_dhn/pks_ks; S=$PC_ROOT/curation_scripts/melanin_pks_ks
export PATH="$HOME/.pixi/bin:$PATH"
set +eu; module load mafft/7.505; module load clipkit/1.3.0; module load zstd 2>/dev/null; set -eu
command -v clipkit > /dev/null || export PATH=/opt/linux/rocky/8.x/x86_64/pkgs/clipkit/1.3.0/bin:$PATH
PX="pixi exec -c conda-forge -c bioconda -s epa-ng==0.3.8 -s raxml-ng==2.0.4 --"
W=$SCRATCH/pks_ks_tree; mkdir -p $W
zstd -dc $D/all_cut.faa.zst > $W/all_cut.faa
# split the cut set by role
$PY - $W/all_cut.faa $R/inputs $D/outgroup/outgroup_ids.txt $R/rep_ids.txt $W <<'PYEOF'
import sys
cut, inp, ogf, repf, w = sys.argv[1:6]
def fa(p):
    out, n, b = {}, None, []
    for l in open(p):
        if l.startswith(">"):
            if n: out[n] = "".join(b)
            n, b = l[1:].split()[0], []
        else: b.append(l.strip())
    if n: out[n] = "".join(b)
    return out
cutd = fa(cut)
def ids(p): return [l[1:].split()[0] for l in open(p) if l.startswith(">")]
for name, path in (("refs_all", f"{inp}/refs_all.faa"), ("decoys_all", f"{inp}/decoys_all.faa"), ("named_members", f"{inp}/named_members.faa")):
    with open(f"{w}/{name}.cut.faa", "w") as fo:
        for i in ids(path): fo.write(f">{i}\n{cutd[i]}\n")
with open(f"{w}/outgroups.cut.faa", "w") as fo:
    for i in [l.strip() for l in open(ogf) if l.strip()]: fo.write(f">{i}\n{cutd[i]}\n")
reps_all = [l.strip() for l in open(repf) if l.strip()]
reps = [i for i in reps_all if i in cutd]
print("representatives without a KS hit (dropped):", len(reps_all) - len(reps))
with open(f"{w}/reps.cut.faa", "w") as fo:
    for i in reps: fo.write(f">{i}\n{cutd[i]}\n")
print("reps", len(reps))
PYEOF
cp $W/reps.cut.faa $D/reps.cut.faa; zstd -qf $D/reps.cut.faa
$PY $PC_ROOT/bin/step5_place.py make-refset --refs $W/refs_all.cut.faa --decoys $W/decoys_all.cut.faa --members $W/named_members.cut.faa \
  --outgroups $W/outgroups.cut.faa --reps $W/reps.cut.faa --out $D/ref_set.faa
T0=$(date +%s)
mafft --auto --thread 4 $D/ref_set.faa > $D/ref_set.aln.faa 2> $D/mafft.log
mafft --version 2> $D/mafft.version || true
clipkit $D/ref_set.aln.faa -m smart-gap -o $D/ref_set.trim.afa > $D/clipkit.log 2>&1
clipkit --version > $D/clipkit.version 2>&1 || true
echo "mafft+clipkit seconds $(( $(date +%s) - T0 ))" | tee $D/time_align.txt
T0=$(date +%s)
$PX raxml-ng --msa $D/ref_set.trim.afa --model LG+G4 --prefix $D/ref --seed 1 --tree 'pars{2}' --threads 4 --workers 2 --redo > $D/raxml.log 2>&1
echo "raxml-ng ML seconds $(( $(date +%s) - T0 ))" | tee $D/time_tree.txt
rm -f $D/ref.raxml.startTree $D/ref.raxml.rba $D/ref.raxml.reduced.phy
echo done
