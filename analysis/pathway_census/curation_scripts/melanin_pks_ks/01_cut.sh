#!/bin/bash
# Fetch candidate proteins (search protein files), hmmsearch KS + KS_C, cut. Needs PC_ROOT. Run: PC_ROOT=... bash 01_cut.sh
set -euo pipefail
: "${PC_ROOT:?}" "${SCRATCH:?}"
PY=/usr/bin/python3.12
R=$PC_ROOT/results/step5/melanin_dhn/pks_joint_id0.8; D=$PC_ROOT/results/step5/melanin_dhn/pks_ks; S=$PC_ROOT/curation_scripts/melanin_pks_ks
set +eu; module load hmmer/3.4; set -eu
W=$SCRATCH/pks_ks; mkdir -p $W
date +%T
$PY $S/fetch_candidate_proteins.py $D/candidate_ids.txt $PC_ROOT/results/search/melanin_myco_full $W/cand_full.faa $D/fetch_missing.tsv 4
cat $R/inputs/refs_all.faa $R/inputs/decoys_all.faa $R/inputs/named_members.faa $D/outgroup/outgroups_full.faa $W/cand_full.faa > $W/all_full.faa
grep -c '>' $W/all_full.faa
date +%T
hmmsearch --cpu 4 -E 1e-5 --domE 1e-5 --domtblout $D/ks_domtbl.txt -o /dev/null $D/pfam_KS_KSC.hmm $W/all_full.faa
date +%T
$PY $S/ks_cut.py --domtbl $D/ks_domtbl.txt --fasta $W/all_full.faa --out-fasta $W/all_cut.faa --out-coords $D/ks_coords.tsv --flank 20
zstd -qf -T0 $W/all_cut.faa -o $D/all_cut.faa.zst
zstd -qf -T0 $W/cand_full.faa -o $D/cand_full.faa.zst
zstd -qf -T0 -c $D/ks_domtbl.txt > $D/ks_domtbl.txt.zst
date +%T; echo done
