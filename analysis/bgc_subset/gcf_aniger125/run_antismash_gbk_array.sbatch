#!/usr/bin/bash -l
#SBATCH -p highclock -N 1 -n 1 -c 8 --mem 24gb --time 2:00:00 --array=1-125%3
#SBATCH --out /bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi_wt_realdata/analysis/bgc_subset/gcf_aniger125/logs/antismash_gbk_aniger.%A_%a.log
# antiSMASH 8.0.4 lite (--taxon fungi --genefinding-gff3 --cb-knownclusters, no --cb-general), KEEPING the region GenBank files
# for BiG-SCAPE. One genome per array task, read from aniger_genomes.tsv (line = task id + 1). All work in $SCRATCH.
# Output: gcf_aniger125/gbk/<LOCUSTAG>/<record>.region###.gbk and the lite tables in gcf_aniger125/tables/.
set -euo pipefail
HERE=/bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi_wt_realdata/analysis/bgc_subset
G=$HERE/gcf_aniger125
RUNS=/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/genome_annotation
SIF=/bigdata/stajichlab/shared/singularity/antismash-standalone-8.0.4.sif
DB=/bigdata/stajichlab/shared/lib/antismash_db
LINE=$(sed -n "$((SLURM_ARRAY_TASK_ID+1))p" $G/aniger_genomes.tsv)
ID=$(echo "$LINE" | cut -f1); NAME=$(echo "$LINE" | cut -f2)
mkdir -p $G/gbk/$ID $G/tables
module load apptainer
W=${SCRATCH:?SCRATCH not set}/gbk_$ID; mkdir -p $W; cd $W
export TMPDIR=$W/tmp; mkdir -p $TMPDIR
zcat $RUNS/$NAME/predict_results/$NAME.gff3.gz > $ID.gff3
zcat $RUNS/$NAME/predict_results/$NAME.scaffolds.fa.gz > $ID.fa
t0=$(date +%s)
apptainer exec --bind $DB:$DB,$W:$W,$TMPDIR:$TMPDIR $SIF \
  antismash --taxon fungi --databases $DB --output-dir $W/out --genefinding-gff3 $ID.gff3 \
    --cb-knownclusters --no-zip-output -c ${SLURM_CPUS_ON_NODE:-8} $ID.fa
t1=$(date +%s)
n=$(ls $W/out/*.region*.gbk 2>/dev/null | wc -l)
cp $W/out/*.region*.gbk $G/gbk/$ID/ 2>/dev/null || true
J=$(ls $W/out/*.json | head -1)
/usr/bin/python3.12 $HERE/extract_antismash_subset.py $J $G/tables $ID --mode lite --topn 5
echo -e "$ID\t$NAME\t$((t1-t0))\t$n" >> $G/timings_gbk.tsv
rm -rf $W
