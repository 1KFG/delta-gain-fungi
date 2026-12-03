#!/usr/bin/bash -l
#SBATCH -p highclock -N 1 -n 1 -c 8 --mem 24gb --time 2:00:00 --array=1-25%3
#SBATCH --out /bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/validated_clusters_bfdwide_20261202/logs/scan.%A_%a.log
# Anchor-only scan (EBC request 064, broader than the 67 panel genomes): DIAMOND blastp of the 15 anchor proteins (anchors.faa)
# against chunk N of the BFD proteomes (about 1,000 genomes per chunk). Keeps the best hit per (genome, anchor); e-value <= 1e-4, qcov >= 50.
set -euo pipefail
module load diamond/2.1.12
W=/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/validated_clusters_bfdwide_20261202
P=/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/input/pep
N=$(printf "%02d" $SLURM_ARRAY_TASK_ID)
LIST=$W/chunks/chunk_$N.txt
[ -s $LIST ] || { echo "no chunk $N"; exit 0; }
T=${SCRATCH:?}/scan_$N; mkdir -p $T; cd $T
export W N; t0=$(date +%s)
while read -r f; do zcat $P/$f 2>/dev/null || echo "skipped $f" >> $W/out/skipped_proteomes.txt; done < $LIST > db.faa
t1=$(date +%s)
diamond makedb --in db.faa -d db --threads 8 --quiet
t2=$(date +%s)
diamond blastp -q $W/anchors.faa -d db -o hits.tsv --outfmt 6 qseqid sseqid pident length qlen slen evalue bitscore qcovhsp \
  --sensitive -e 1e-4 --max-target-seqs 0 --threads 8 --quiet
t3=$(date +%s)
/usr/bin/python3.12 - <<'PY'
import gzip,os
best={}
for l in open('hits.tsv'):
    f=l.rstrip('\n').split('\t')
    if float(f[8])<50: continue
    k=(f[1].split('_')[0],f[0])
    if k not in best or float(f[7])>float(best[k][7]): best[k]=f
n=os.environ.get('N','00')
with gzip.open(os.environ['W']+f'/out/best_hits_chunk_{n}.tsv.gz','wt') as fh:
    fh.write('genome\tanchor\tsseqid\tpident\talign_len\tqlen\tslen\tevalue\tbitscore\tqcov\n')
    for (g,q),f in sorted(best.items()): fh.write('\t'.join([g,q,f[1],f[2],f[3],f[4],f[5],f[6],f[7],f[8]])+'\n')
print(len(best),'best hits')
PY
t4=$(date +%s)
echo -e "chunk_$N\tgenomes=$(wc -l < $LIST)\tcat=$((t1-t0))s\tmakedb=$((t2-t1))s\tblastp=$((t3-t2))s\ttotal=$((t4-t0))s" >> $W/out/timings.tsv
rm -rf $T
