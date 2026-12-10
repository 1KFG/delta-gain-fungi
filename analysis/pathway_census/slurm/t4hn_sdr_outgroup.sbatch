#!/bin/bash
#SBATCH -p intel
#SBATCH --constraint=""
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=06:00:00
#SBATCH --job-name=t4hn_sdr_outgroup
#SBATCH --output=t4hn_sdr_outgroup_%j.log
# Broader SDR outgroup for the t4hn_reductase placement (sample of 60 genomes, Pfam PF00106 hits,
# near-t4hn hits removed, 40 kept), then alignment and IQ-TREE with 1,000 UFBoot.
# Required env: PC_ROOT (analysis/pathway_census). Writes to results/t4hn_tblastn/overlap_check/sdr_outgroup/.
# Proteomes are read from seqdb/genomes.tsv; intermediates go to $SCRATCH. No BASH_SOURCE is used.
set -euo pipefail
module load hmmer/3.4
module load diamond/2.1.7
module load mafft/7.505
module load iqtree/3.0.1
PFAM="/srv/projects/db/pfam/current/Pfam-A.hmm"
SEQDB="/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/seqdb/genomes.tsv"
OC="${PC_ROOT:?}/results/t4hn_tblastn/overlap_check"
OUT="$OC/sdr_outgroup"
TMP="${SCRATCH:?}/sdr_outgroup"
mkdir -p "$OUT" "$TMP"
cd "$TMP"

# 1. Sample 60 genomes (seed 42) and concatenate their proteomes, prefixing each header with the genome ID.
cut -f1,3 "$SEQDB" | shuf -n 60 --random-source=<(yes 42) > sampled_genomes.tsv
: > concat.faa
while IFS=$'\t' read -r gid pfile; do
  zcat "$pfile" | awk -v g="$gid" '/^>/{print ">" g "|" substr($0,2); next} {print}' >> concat.faa
done < sampled_genomes.tsv

# 2. Pfam PF00106 (adh_short) with gathering threshold.
# hmmfetch needs an SSI index, which the Pfam directory lacks; extract the PF00106 block directly.
awk 'BEGIN{RS="\n//\n"; ORS="\n//\n"} /\nACC +PF00106\./ {print}' "$PFAM" > sdr.hmm
test "$(grep -c '^HMMER3' sdr.hmm)" -eq 1 || { echo "PF00106 block not found exactly once"; exit 1; }
hmmsearch --cut_ga --noali --cpu 8 --tblout sdr.tbl sdr.hmm concat.faa > /dev/null
awk '!/^#/ {print $1}' sdr.tbl | sort -u > sdr_ids.txt
python3.12 - <<'PY'
import os
ids = set(open("sdr_ids.txt").read().split())
keep = False
with open("concat.faa") as fh, open("sdr_candidates.faa", "w") as out:
    for line in fh:
        if line.startswith(">"):
            keep = line[1:].split()[0] in ids
        if keep:
            out.write(line)
PY
echo "SDR candidates: $(grep -c '>' sdr_candidates.faa)"

# 3. DIAMOND: candidates vs t4hn references and the 87 target proteins (exclusion set).
cat "${PC_ROOT}/refs/melanin_dhn/t4hn_reductase.faa" "$OC/overlap_proteins.faa" > exclusion.faa
diamond makedb --in exclusion.faa -d exclusion --quiet
diamond blastp --query sdr_candidates.faa --db exclusion --evalue 1e-5 --threads 8 \
  --outfmt 6 qseqid sseqid evalue --out diamond_hits.tsv --quiet
# The selection script keeps candidates with no hit at evalue <= 1e-5; it takes the first column as the query ID.

# 4. Select 40 outgroup proteins, one per genome, seed 42.
python3.12 "${PC_ROOT}/t4hn_sdr_outgroup_select.py" sdr_candidates.faa diamond_hits.tsv outgroup_candidates.faa 40 42
cp outgroup_candidates.faa sampled_genomes.tsv sdr_ids.txt diamond_hits.tsv "$OUT/"

# 5. Combined alignment: placement2 input (96 seqs incl. 4 OUT_) plus the 40 SDR outgroup seqs.
cat "$OC/placement2_input.faa" outgroup_candidates.faa > combined.faa
mafft --auto --thread 8 combined.faa > combined_aln.faa
cp combined_aln.faa "$OUT/placement3_aln.faa"

# 6. IQ-TREE, fixed model (same as placement2), 1,000 UFBoot.
iqtree3 -s combined_aln.faa -m Q.PFAM+I+G4 -B 1000 -T 8 --prefix placement3 -quiet
cp placement3.treefile placement3.contree placement3.iqtree placement3.log "$OUT/"
echo "done"
