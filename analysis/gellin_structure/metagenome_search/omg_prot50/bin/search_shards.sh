#!/bin/bash
# hmmsearch GllWide, HADtail and ricin_pfam against OMG_prot50 shards. Usage: search_shards.sh SHARD...
set -euo pipefail
module load hmmer/3.3.2
B=/bigdata/stajichlab/shared/projects/BFD/omg_prot50
P=/bigdata/stajichlab/shared/projects/BFD/logan_proteins/human_search
S="${SCRATCH:?SCRATCH not set}"
for n in "$@"; do
  t=$(printf %05d $n); f=$S/omg_$t.faa
  zstd -dc $B/fasta/omg50_$t.faa.zst | sed '/^>/!s/[-*]//g' > $f   # strip gap/stop characters that Easel rejects
  for p in GllWide HADtail ricin_pfam; do
    hmmsearch --cpu 2 -Z 207248723 --domZ 207248723 -E 1e-5 --domE 1e-3 \
      --tblout $B/hmmsearch/$p.$t.tbl --domtblout $B/hmmsearch/$p.$t.dom -o /dev/null $P/$p.hmm $f
  done
  rm -f $f; echo "shard $t done $(date +%T)"
done
