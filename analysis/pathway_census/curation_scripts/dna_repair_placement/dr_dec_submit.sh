#!/bin/bash
# Extraction reads the protein files the search used, from the chunk manifest (PC_MANIFEST, PC_ALIASES; extract --proteins-manifest/--aliases). Originally run with PC_SEARCHED/PC_ALIAS (same files; 23,376 paths identical).
# Submit extraction (from the search protein files) and prepare for one decoy tree of dr_dec (run from analysis/pathway_census; DR_RESDIR=dna_repair_dec DR_TREES=trees3.tsv).
T=$1; N=$PWD/results/step5/dna_repair_dec; D=$PWD/curation_scripts/dna_repair_placement
mkdir -p $N/$T; [ -d $N/inputs_$T ] || cp -r $PWD/results/step5/dna_repair/inputs_$T $N/
E=$(PC_ROOT=$PWD PC_STEP=$T PC_CAND_DIR=$PWD/results/search/dr_${T}_union PC_OUT=$N/$T PC_MANIFEST=$PWD/results/manifests/chunk_manifest.size1000.tsv.zst PC_ALIASES=$PWD/results/manifests/prefix_aliases.6rows.tsv sbatch --parsable --export=ALL -p intel -c 4 --mem=6G -t 04:00:00 -J dec_ex_$T -D $PWD/logs_dr $PWD/slurm/extract_only.sbatch)
P=$(PC_ROOT=$PWD PC_TREE=$T PC_CAP=300 sbatch --parsable --export=ALL --dependency=afterok:$E -J dec_prep_$T -D $PWD/logs_dr $D/dr_prepare.sbatch)
echo "$T extract $E prepare $P"
