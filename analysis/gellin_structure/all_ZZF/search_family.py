#!/usr/bin/env python3
"""phmmer of the query set against every target proteome (fixed -Z so E-values are comparable across genomes)."""
import sys, os, gzip, subprocess, tempfile, shutil
from multiprocessing import Pool
D = "/bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi/analysis/gellin_structure/all_ZZF"
Z = "10000000"
def run(row):
    loc, path = row[0], row[-1]
    out = f"{D}/tbl/{loc}.tbl"
    if os.path.exists(out): return loc
    with tempfile.TemporaryDirectory(dir=os.environ.get("SCRATCH")) as td:
        with gzip.open(path, "rt") as fi, open(td + "/p.faa", "w") as fo: shutil.copyfileobj(fi, fo)
        subprocess.run(["phmmer", "--cpu", "1", "--noali", "-Z", Z, "-E", "1e-3", "--tblout", td + "/t.tbl", D + "/queries.faa", td + "/p.faa"],
                       check=True, stdout=subprocess.DEVNULL)
        shutil.copy(td + "/t.tbl", out + ".tmp")
    os.rename(out + ".tmp", out)
    return loc
if __name__ == "__main__":
    rows = [l.rstrip("\n").split("\t") for l in open(D + "/targets.tsv") if l.strip()]
    with Pool(int(sys.argv[1])) as p:
        for i, loc in enumerate(p.imap_unordered(run, rows)):
            if i % 50 == 0: print(i, loc, flush=True)
    print("done", len(rows))
