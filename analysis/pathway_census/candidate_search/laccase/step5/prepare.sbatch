#!/bin/bash
# Copy of slurm/step5_prepare_ident.sbatch for the laccase-family step: extraction through the chunk manifest and the cluster identity chosen by rule (2026-12-02).
# Census step 5, part 1: cut domains, cluster, reference alignment, reference tree, clades.
# All paths come from environment variables (no BASH_SOURCE). Submit from the worktree root:
#   PC_STEP=phytoene_synthase sbatch analysis/pathway_census/slurm/step5_prepare.sbatch
# Required: PC_STEP. Optional: PC_PATHWAY (carotenoid), PC_MAX_REPS (300), PC_OUTGROUP_FA (a FASTA path,
# else the tree is rooted on the decoys; may hold several sequences: rooting on their MRCA), PC_ROOT, PC_SEQDB.
# Step-5 v2 options (all optional; unset gives the v1 behaviour):
#   PC_MEMBERS_FA      FASTA of named tree members (role named_member; tree leaves only)
#   PC_MEMBERS_PROV    the named-member provenance.tsv (class of each member)
#   PC_REF_CLASSES     TSV accession<TAB>class for the references (turns on lineage subclades with the two above)
#   PC_OUTGROUP_ROLE   role written for outgroup leaves (v1: outgroup; v2: tree_outgroup)
#   PC_DECOYS_FA       FASTA of the decoys to put in the tree (default: refs/<pathway>/decoys/<step>.faa; see bin/filter_decoys_for_tree.py)
#   PC_REFS_FA (reference FASTA override), PC_MIN_COV (mmseqs -c, 0.8; 1.0 with PC_MIN_SEQ_ID=1.0 keeps every distinct sequence)
#   PC_RAXML_THREADS (4), PC_RAXML_WORKERS (unset; raxml-ng 2.0.4 aborts with 'core oversubscription' for 8 threads x 1 worker on this MSA, MEASURED), PC_RAXML_STARTS (pars{5},rand{5}), PC_OUT (output folder)
#SBATCH -p intel
#SBATCH -c 16
#SBATCH --mem=48G
#SBATCH -t 6:00:00
#SBATCH -J lac_s5_prep
#SBATCH -o step5_prepare_%j.out
set -euo pipefail
: "${PC_STEP:?set PC_STEP}" "${PC_MANIFEST:?set PC_MANIFEST}" "${PC_ALIASES:?set PC_ALIASES}"
PC_PATHWAY=${PC_PATHWAY:-carotenoid}
PC_ROOT=${PC_ROOT:-/bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi_wt_realdata/analysis/pathway_census}
PC_SEQDB=${PC_SEQDB:-/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/seqdb}
PC_MAX_REPS=${PC_MAX_REPS:-300}
PC_CAND_DIR=${PC_CAND_DIR:-$PC_ROOT/results/search/${PC_PATHWAY}_full}
OUT=${PC_OUT:-$PC_ROOT/results/step5/$PC_PATHWAY/$PC_STEP}
PY=/usr/bin/python3.12
TOOL=$PC_ROOT/bin/step5_place.py
export PATH="$HOME/.pixi/bin:$PATH"
# module scripts are not safe under set -e / set -u; check the tools afterwards
set +eu
module load samtools/1.19.2
module load mmseqs2/17-b804f
module load mafft/7.505
module load clipkit/1.3.0
module load hmmer/3.4
set -eu
# the clipkit module loads miniconda3, whose `conda activate` fails in a batch shell (MEASURED, job 32376289);
# the install has its own interpreter, so fall back to its bin directory
command -v clipkit > /dev/null || export PATH=/opt/linux/rocky/8.x/x86_64/pkgs/clipkit/1.3.0/bin:$PATH
for t in samtools mmseqs mafft clipkit hmmbuild zstd pixi; do
  command -v $t > /dev/null || { echo "tool not found after module load: $t" >&2; exit 1; }
done
PX="pixi exec -c conda-forge -c bioconda -s epa-ng==0.3.8 -s raxml-ng==2.0.4 --"
W="${SCRATCH:?SCRATCH not set}/step5_${PC_STEP}"; mkdir -p "$W" "$OUT"
REFS=${PC_REFS_FA:-$PC_ROOT/refs/$PC_PATHWAY/$PC_STEP.faa}   # PC_REFS_FA: a reference FASTA that replaces the one in refs/ (v2 runs; refs/ stays unchanged)
DECOYS=${PC_DECOYS_FA:-$PC_ROOT/refs/$PC_PATHWAY/decoys/$PC_STEP.faa}
OG=${PC_OUTGROUP_FA:-}
CPUS=${SLURM_CPUS_PER_TASK:-8}

# 1. cut domains from the protein files the search used (chunk manifest; owner decision 2026-11-27), not from seqdb
$PY $TOOL extract --candidates $PC_CAND_DIR/candidates.chunk*.PROVISIONAL.tsv.zst --step $PC_STEP \
  --seqdb $PC_SEQDB --proteins-manifest $PC_MANIFEST --aliases $PC_ALIASES --out-fasta $OUT/domains.faa --out-coords $OUT/domain_coords.tsv \
  --out-fail $OUT/extract_failures.tsv --out-json $OUT/extract_summary.json --workers $CPUS

# 2. cluster at 80% coverage (both directions); identity by the rule of the step 5 run of 2026-11-24 (PROPOSED): the lowest of
#    0.5 0.6 0.7 0.8 0.9 0.95 that gives at least 100 clusters, 0.95 if none. The counts are written to cluster_counts_by_identity.tsv.
: > $OUT/cluster_counts_by_identity.tsv; echo -e "min_seq_id\tclusters" >> $OUT/cluster_counts_by_identity.tsv
CHOSEN=""
for ID in 0.5 0.6 0.7 0.8 0.9 0.95; do
  mmseqs easy-cluster $OUT/domains.faa $W/clu_$ID $W/tmp_$ID --min-seq-id $ID -c ${PC_MIN_COV:-0.8} --cov-mode 0 --threads $CPUS > $W/mm_$ID.log 2>&1
  N=$(cut -f1 $W/clu_${ID}_cluster.tsv | sort -u | wc -l)
  echo -e "$ID\t$N" >> $OUT/cluster_counts_by_identity.tsv
  if [ -z "$CHOSEN" ] && [ "$N" -ge 100 ]; then CHOSEN=$ID; break; fi
done
[ -n "$CHOSEN" ] || CHOSEN=0.95
echo "chosen identity $CHOSEN" | tee $OUT/chosen_identity.txt
cp $W/clu_${CHOSEN}_cluster.tsv $OUT/clusters.tsv
mmseqs version > $OUT/mmseqs.version
zstd -qf -T0 $OUT/clusters.tsv
$PY $TOOL select-reps --clusters $OUT/clusters.tsv.zst --genomes $PC_ROOT/results/genomes.tsv.zst \
  --max-reps $PC_MAX_REPS --seed 1 --out-ids $OUT/rep_ids.txt --out-report $OUT/reps_by_phylum.tsv \
  --out-json $OUT/reps_summary.json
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

# 3. alignment set: refs + decoys + named members + outgroups + representatives; ids made safe for raxml/epa
$PY $TOOL make-refset --refs $REFS --decoys $DECOYS ${PC_MEMBERS_FA:+--members $PC_MEMBERS_FA} \
  ${OG:+--outgroups $OG} --reps $OUT/reps.faa --out $OUT/ref_set.faa
mafft --auto --thread $CPUS $OUT/ref_set.faa > $OUT/ref_set.aln.faa 2> $OUT/mafft.log
mafft --version 2> $OUT/mafft.version || true
clipkit $OUT/ref_set.aln.faa -m smart-gap -o $OUT/ref_set.trim.afa > $OUT/clipkit.log 2>&1
clipkit --version > $OUT/clipkit.version 2>&1 || true

RAXML_STARTS=${PC_RAXML_STARTS:-}
[ -n "$RAXML_STARTS" ] || RAXML_STARTS='pars{5},rand{5}'
# 4. reference tree, LG+G4 (epa-ng rejects some matrices). raxml-ng uses few threads on a small MSA.
$PX raxml-ng --check --msa $OUT/ref_set.trim.afa --model LG+G4 --prefix $W/chk --redo > $OUT/raxml_check.log 2>&1 || true
$PX raxml-ng --msa $OUT/ref_set.trim.afa --model LG+G4 --prefix $OUT/ref --threads ${PC_RAXML_THREADS:-4} ${PC_RAXML_WORKERS:+--workers $PC_RAXML_WORKERS} --seed 1 \
  --tree $RAXML_STARTS --redo > $OUT/raxml.log 2>&1
rm -f $OUT/ref.raxml.startTree $OUT/ref.raxml.rba $OUT/ref.raxml.reduced.phy

# 5. clades; exit code 3 means the references do not form a clade free of decoys (a result)
OGARG=""; [ -n "$OG" ] && OGARG="--outgroup $OG"
EXTRA=""
[ -n "${PC_MEMBERS_FA:-}" ] && EXTRA="$EXTRA --members-fa $PC_MEMBERS_FA"
[ -n "${PC_OUTGROUP_ROLE:-}" ] && EXTRA="$EXTRA --outgroup-role $PC_OUTGROUP_ROLE"
if [ -n "${PC_REF_CLASSES:-}" ] && [ -n "${PC_MEMBERS_PROV:-}" ]; then
  $PY $TOOL make-labels --refs $REFS --ref-classes $PC_REF_CLASSES ${PC_MEMBERS_FA:+--members $PC_MEMBERS_FA} \
    --provenance $PC_MEMBERS_PROV --step $PC_STEP --out $OUT/labelled_leaves.tsv
  EXTRA="$EXTRA --labels $OUT/labelled_leaves.tsv"
fi
set +e
$PY $TOOL clades --tree $OUT/ref.raxml.bestTree --refs $REFS --decoys $DECOYS $OGARG $EXTRA \
  --reps $OUT/rep_ids.txt --step $PC_STEP --out-dir $OUT
rc=$?
set -e
echo "step5_prepare done rc=$rc $(date +%T)"
exit $rc  # a non-zero code (3: references do not form a clade free of decoys) stops afterok jobs
