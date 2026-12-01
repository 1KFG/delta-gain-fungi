#!/bin/bash
# Domain extraction only (step5_place.py extract) for a candidate folder; the prepare job then reuses it (PC_SKIP_EXTRACT=1).
# PC_MANIFEST (chunk manifest) and PC_ALIASES: read each protein from the file the search used (owner decision 2026-11-27).
# Required: PC_ROOT, PC_STEP, PC_CAND_DIR, PC_OUT. Optional: PC_SEQDB. No BASH_SOURCE.
#SBATCH -p intel
#SBATCH -c 8
#SBATCH --mem=16G
#SBATCH -t 08:00:00
#SBATCH -J pc_extract
#SBATCH -o pc_extract_%j.out
set -euo pipefail
: "${PC_ROOT:?}" "${PC_STEP:?}" "${PC_CAND_DIR:?}" "${PC_OUT:?}"
PC_SEQDB=${PC_SEQDB:-/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/seqdb}
set +eu
module load samtools/1.19.2
set -eu
mkdir -p "$PC_OUT"
/usr/bin/python3.12 $PC_ROOT/bin/step5_place.py extract --candidates $PC_CAND_DIR/candidates.chunk*.PROVISIONAL.tsv.zst --step $PC_STEP \
  --seqdb $PC_SEQDB --out-fasta $PC_OUT/domains.faa --out-coords $PC_OUT/domain_coords.tsv \
  --out-fail $PC_OUT/extract_failures.tsv --out-json $PC_OUT/extract_summary.json --workers ${SLURM_CPUS_PER_TASK:-8} \
  ${PC_MANIFEST:+--proteins-manifest $PC_MANIFEST --aliases ${PC_ALIASES:?set PC_ALIASES with PC_MANIFEST}}
