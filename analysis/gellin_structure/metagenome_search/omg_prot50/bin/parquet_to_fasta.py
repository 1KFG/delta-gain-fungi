#!/usr/bin/python3.12
"""Convert OMG_prot50 parquet shards to hmmsearch-ready FASTA.

Per shard NNNNN writes, in --outdir:
  omg50_NNNNN.faa.zst      >OMG50_NNNNN_<row>  (one sequence line, no wrapping)
  omg50_NNNNN.ids.tsv.zst  short_id, length, full original id
  omg50_NNNNN.stats.json   rows, residue counts, non-standard characters seen
Usage: parquet_to_fasta.py --indir DIR --outdir DIR SHARD [SHARD ...]
"""
import argparse, collections, glob, json, os, site, subprocess, sys
sys.path.insert(0, site.getusersitepackages())
import pyarrow.parquet as pq

ap = argparse.ArgumentParser()
ap.add_argument("--indir", required=True)
ap.add_argument("--outdir", required=True)
ap.add_argument("shards", nargs="+", type=int)
a = ap.parse_args()
STD = set("ACDEFGHIKLMNPQRSTVWY")

for n in a.shards:
    src = sorted(glob.glob(f"{a.indir}/train-{n:05d}-of-*.parquet"))
    if len(src) != 1:
        sys.exit(f"shard {n}: expected 1 file, found {len(src)}")
    tag = f"{n:05d}"
    fa = f"{a.outdir}/omg50_{tag}.faa.zst"; ids = f"{a.outdir}/omg50_{tag}.ids.tsv.zst"
    pf = subprocess.Popen(["zstd", "-q", "-T1", "-3", "-f", "-o", fa + ".tmp"], stdin=subprocess.PIPE, text=True, bufsize=1 << 20)
    pi = subprocess.Popen(["zstd", "-q", "-T1", "-3", "-f", "-o", ids + ".tmp"], stdin=subprocess.PIPE, text=True, bufsize=1 << 20)
    rows = 0; res = 0; odd = collections.Counter(); empty = 0
    for batch in pq.ParquetFile(src[0]).iter_batches(batch_size=50000, columns=["id", "sequence"]):
        i_col = batch.column(0).to_pylist(); s_col = batch.column(1).to_pylist()
        out_f = []; out_i = []
        for full, seq in zip(i_col, s_col):
            sid = f"OMG50_{tag}_{rows}"; rows += 1
            if not seq: empty += 1; continue
            res += len(seq)
            extra = set(seq) - STD
            if extra:
                for c in extra: odd[c] += 1
            out_f.append(f">{sid}\n{seq}\n"); out_i.append(f"{sid}\t{len(seq)}\t{full}\n")
        pf.stdin.write("".join(out_f)); pi.stdin.write("".join(out_i))
    for p in (pf, pi):
        p.stdin.close()
        if p.wait() != 0: sys.exit(f"shard {n}: zstd failed")
    os.replace(fa + ".tmp", fa); os.replace(ids + ".tmp", ids)
    json.dump({"shard": n, "source": os.path.basename(src[0]), "rows": rows, "empty_skipped": empty,
               "residues": res, "records_with_nonstandard": dict(odd)}, open(f"{a.outdir}/omg50_{tag}.stats.json", "w"))
    print(f"shard {tag}: {rows} rows, {res} residues, nonstandard chars {dict(odd)}", flush=True)
