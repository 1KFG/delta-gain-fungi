#!/usr/bin/env python3
"""hmmsearch gll.hmm against every BFD proteome in seqdb. Fixed -Z/--domZ = 253,877,499 (BFD protein count) so E-values are comparable."""
import sys, os, subprocess, hashlib
from multiprocessing import Pool
D = "/bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi/analysis/gellin_structure/all_ZZF/gll_bfd_wide"
R = "/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs"
Z = "253877499"
def run(chunk):
    k, locs = chunk
    out = f"{D}/shards/shard{k:03d}.domtbl"
    if os.path.exists(out): return k, 0
    n = 0
    with open(out + ".tmp", "w") as fo:
        for loc in locs:
            f = f"{R}/seqdb/proteins/{hashlib.sha1(loc.encode()).hexdigest()[:2]}/{loc}.proteins.fa.gz"
            if not os.path.exists(f): continue
            p = subprocess.run(f"zcat {f} | hmmsearch --cpu 1 --noali -Z {Z} --domZ {Z} -E 1e-3 --domE 1e-3 --domtblout /dev/stdout {D}/gll.hmm - | grep -v '^#'",
                               shell=True, capture_output=True, text=True)
            fo.write(p.stdout); n += 1
    os.rename(out + ".tmp", out)
    return k, n
if __name__ == "__main__":
    locs = [l.split("\t")[0] for l in open(R + "/seqdb/genomes.tsv") if l.strip()]
    nch = 160
    chunks = [(k, locs[k::nch]) for k in range(nch)]
    with Pool(int(sys.argv[1])) as pool:
        for k, n in pool.imap_unordered(run, chunks): print("shard", k, n, flush=True)
    print("done", len(locs))
