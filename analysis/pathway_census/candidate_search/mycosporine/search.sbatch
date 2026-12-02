#!/usr/bin/bash -l
#SBATCH -p highclock -c 32 -N 1 -n 1 --mem 128gb --time 2-00:00:00
#SBATCH --out candidate_search/mycosporine/logs/search.%A.log
# diamond of 6 queries against the 1KFG fungal 5k proteome database (owner's earlier db).
set -euo pipefail
module load diamond/2.1.21
D=$PWD/candidate_search/mycosporine   # run from analysis/pathway_census
R=$PWD/results/mycosporine_candidates
DB=/bigdata/stajichlab/shared/projects/Mycosporine/db/fungi_5k.dmnd
mkdir -p $R
/usr/bin/python3.12 $D/build_queries.py $R
diamond blastp --very-sensitive -e 1e-10 --max-target-seqs 0 --threads ${SLURM_CPUS_ON_NODE:-32} \
  --query $R/queries.faa --db $DB --out $R/diamond_hits.tsv \
  --outfmt 6 qseqid sseqid pident length qlen slen qstart qend sstart send evalue bitscore
test -s $R/diamond_hits.tsv || { echo "no hits written" >&2; exit 1; }
wc -l $R/diamond_hits.tsv
