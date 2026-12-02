#!/bin/bash
# Clade definition for laccase_agaricomycotina when the 13 references do not share one clade (prepare.sbatch exits 3).
# The target is defined by the 10 Agaricomycete references; the 3 Cryptococcus references (also the references of laccase_diphenol)
# become labelled non-target (named) leaves. Same tree, same rule (largest side). Run from analysis/pathway_census.
set -euo pipefail
O=results/step5/melanin_laccase/laccase_agaricomycotina; T=results/step5/laccase_inputs/tree
cp -n $O/clade_report.json $O/clade_report.13refs_one_group.json
/usr/bin/python3.12 - <<'PY'
refs = open("refs/melanin_laccase/laccase_agaricomycotina.faa").read().split(">")[1:]
crypto = {"Q55P57", "J9VY90", "J9VQZ4"}
T = "results/step5/laccase_inputs/tree/"
open(T + "refs_agaricomycetes10.faa", "w").write("".join(">" + r for r in refs if r.split()[0] not in crypto))
open(T + "members_plus_cryptococcus.faa", "w").write(open(T + "members.faa").read() + "".join(">" + r for r in refs if r.split()[0] in crypto))
PY
/usr/bin/python3.12 bin/step5_multi_ref_clades.py --tree $O/ref.raxml.bestTree --refs $T/refs_agaricomycetes10.faa --decoys $T/decoys.faa \
  --outgroup $T/outgroups.faa --members-fa $T/members_plus_cryptococcus.faa --outgroup-role tree_outgroup \
  --reps $O/rep_ids.txt --step laccase_agaricomycotina --out-dir $O
