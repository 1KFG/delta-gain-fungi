#!/bin/bash -l
# Search all targets, 7 genomes at a time, largest first (run inside an 8-CPU job).
set -eo pipefail
D=${1:?usage: 03_run_all.sh <tblastn_fn dir>}
module load hmmer/3.4 ncbi-blast/2.17.0+
tail -n+2 $D/targets.tsv | awk -F'\t' '{print $9+0"\t"$1"\t"$2}' | sort -k1,1nr | cut -f2,3 | tr '\t' ' ' \
 | xargs -P 7 -L 1 bash -c 'bash '$D'/bin/02_search_genome.sh $0 $1 '$D' || echo FAILED $0 $1'
echo "done: $(ls $D/hits/*.done | wc -l) of $(tail -n+2 $D/targets.tsv | wc -l)"
