#!/bin/bash
# RECORD: run with the older extract interface (--searched, --alias, --newer-than; seqdb fallback for genomes rewritten after the search). After the merge of main (PR #34) extract reads the protein file the search used via --proteins-manifest/--aliases (PC_MANIFEST, PC_ALIASES; see results/manifests/chunk_manifest.size1000.tsv.zst); --newer-than was not carried over. Re-running this script needs that change.
# Extract the domains of one step from the MERGED candidate set (re-searched genomes replaced), reading each protein from the file named in searched.chunk*.tsv (the current file; no seqdb fallback, no --newer-than).
# Also writes candidates_step.tsv (rows of the step). Env: PC_ROOT PC_STEP PC_SEARCH (results/search/<name>) PC_OUT. 2026-11-28.
#SBATCH -p intel
#SBATCH -t 4:00:00
#SBATCH -o extract_v2_%j.out
set -euo pipefail
: "${PC_ROOT:?}" "${PC_STEP:?}" "${PC_SEARCH:?}" "${PC_OUT:?}"
OUT=$PC_OUT; CAND=$PC_ROOT/results/search/$PC_SEARCH; mkdir -p $OUT
PY=/usr/bin/python3.12; TOOL=$PC_ROOT/bin/step5_place.py
CPUS=${SLURM_CPUS_PER_TASK:-8}
$PY $TOOL extract --candidates $CAND/candidates.chunk*.PROVISIONAL.tsv.zst --step $PC_STEP --seqdb /bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/seqdb \
  --searched $CAND/searched.chunk*.tsv --alias $PC_ROOT/prefix_aliases.tsv \
  --out-fasta $OUT/domains.faa --out-coords $OUT/domain_coords.tsv --out-fail $OUT/extract_failures.tsv --out-json $OUT/extract_summary.json --workers $CPUS
cat $OUT/extract_summary.json
$PY - "$CAND" $PC_STEP $OUT/candidates_step.tsv <<'PYEOF'
import glob, subprocess, sys
d, step, out = sys.argv[1:4]
first = True
with open(out, "w") as fo:
    for p in sorted(glob.glob(f"{d}/candidates.chunk*.PROVISIONAL.tsv.zst")):
        txt = subprocess.run(["zstd", "-dc", p], check=True, capture_output=True).stdout.decode().splitlines()
        hdr = [l for l in txt if not l.startswith("#")][0]
        if first:
            fo.write(hdr + "\n"); first = False
        fo.writelines(l + "\n" for l in txt if not l.startswith("#") and l != hdr and l.split("\t")[-1] == step)
PYEOF
echo "extract_v2 done $(date +%T)"
