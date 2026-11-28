#!/bin/bash
# Rebuild the 18 DNA repair trees from the fixed extraction (domains.faa of dna_repair_v2). New folder dna_repair_v3; old trees are records.
# Keeps at most 10 prepare jobs (4 CPUs each) running or pending. Then runs dr_advance.sh (place, 50 NNI bootstrap replicates, stability) for finished trees.
# Run from analysis/pathway_census with DR_RESDIR=dna_repair_v3 exported.
export DR_RESDIR=dna_repair_v3
OLD=$PWD/results/step5/dna_repair; V2=$PWD/results/step5/dna_repair_v2; NEW=$PWD/results/step5/dna_repair_v3; D=$PWD/curation_scripts/dna_repair_placement
mkdir -p $NEW $PWD/logs_dr
ORDER="pikk snf2 muts sf2hel xpg_nuc ercc4 ligase mutl hhgpd reca chek yfam ku photolyase udg uvrd rad52 mgmt_atl"
for T in $ORDER; do mkdir -p $NEW/$T; cp $V2/$T/{domains.faa,domain_coords.tsv,extract_summary.json,extract_failures.tsv} $NEW/$T/; [ -d $NEW/inputs_$T ] || cp -r $OLD/inputs_$T $NEW/; done
for T in $ORDER; do
  while [ "$(squeue -u $USER -h -o %j | grep -c '^dr3_prep_')" -ge 10 ]; do $D/dr_advance.sh >/dev/null 2>&1; sleep 60; done
  n=$(awk -F'\t' -v t=$T '$1==t{n=split($2,a,","); print n}' $D/trees.tsv); cap=$(( n*100>300 ? n*100 : 300 ))
  j=$(PC_ROOT=$PWD PC_TREE=$T PC_CAP=$cap sbatch --parsable --export=ALL -J dr3_prep_$T -D $PWD/logs_dr $D/dr_prepare.sbatch); echo "$(date +%T) $T $cap $j"
done
while [ "$(ls $NEW/*/.stab_job 2>/dev/null | wc -l)" -lt 18 ]; do $D/dr_advance.sh; sleep 60; done
echo ALLDONE
