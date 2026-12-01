#!/bin/bash
# RECORD: run with the old extract_only.sbatch interface (PC_SEARCHED, PC_ALIAS). After the merge of main (PR #34) that interface is PC_MANIFEST + PC_ALIASES (extract --proteins-manifest/--aliases); to re-run, build a chunk manifest (locustag, proteins_path) from the searched.chunk*.tsv files and set PC_MANIFEST.
# Re-extract (from the protein files the search used) and re-place the 18 DNA repair trees on their EXISTING tree files (no tree rebuild).
# Old results stay in results/step5/dna_repair/ (record). New results: results/step5/dna_repair_v2/<tree>. Run from analysis/pathway_census.
OLD=$PWD/results/step5/dna_repair; NEW=$PWD/results/step5/dna_repair_v2; mkdir -p $NEW $PWD/logs_dr
SEARCHED=$(ls $PWD/results/search/dna_repair_full/searched.chunk*.tsv | tr '\n' ' ')
for T in $(tail -n +2 $PWD/curation_scripts/dna_repair_placement/trees.tsv | cut -f1); do
  mkdir -p $NEW/$T; cp -r $OLD/inputs_$T $NEW/
  for f in ref_set.trim.afa ref.raxml.bestTree ref.raxml.bestModel ref.raxml.log raxml.log clade_report.json target_overlap.tsv rep_ids.txt reps_summary.json prepare_timing.txt clade_members.tsv ref_set.faa; do cp $OLD/$T/$f $NEW/$T/ 2>/dev/null; done
  cp $OLD/$T/clade_members.*.tsv $NEW/$T/; cp -r $OLD/$T/bootstrap_nni $NEW/$T/; cp $OLD/$T/support_bootstrap_nni.raxml.support* $NEW/$T/
  E=$(PC_ROOT=$PWD PC_STEP=$T PC_CAND_DIR=$PWD/results/search/dr_${T}_union PC_OUT=$NEW/$T PC_SEARCHED="$SEARCHED" PC_ALIAS=$PWD/results/manifests/prefix_aliases.6rows.tsv \
     sbatch --parsable --export=ALL -p intel -c 4 --mem=6G -t 06:00:00 -J v2ex_$T -D $PWD/logs_dr $PWD/slurm/extract_only.sbatch)
  DR_RESDIR=dna_repair_v2 $PWD/curation_scripts/dna_repair_placement/dr_submit.sh place $T 8 16G $E > $NEW/$T/.place_job
  echo "$T extract $E place $(cat $NEW/$T/.place_job)"
done
