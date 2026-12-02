#!/usr/bin/env python3
"""Threshold sweep and sibling overlap for the floor pass 2 rows (blm, xpb, rad16_ggr). PROVISIONAL.

Run from analysis/pathway_census. Reads summary/pass2.rows.PROVISIONAL.tsv (written by floor_pass2_summary.py)
and the pass 1 candidate tables. Prints a table. No presence or absence call.
"""
import glob
import io
import subprocess

import pandas as pd

a = pd.read_csv("results/search/dna_repair_floor_pass2/summary/pass2.rows.PROVISIONAL.tsv", sep="\t")
b = []
for f in sorted(glob.glob("results/search/dna_repair_full/candidates.chunk*.PROVISIONAL.tsv.zst")):
    raw = subprocess.run(["zstd", "-dc", f], check=True, capture_output=True).stdout.decode()
    b.append(pd.read_csv(io.StringIO(raw), sep="\t", comment="#"))
b = pd.concat(b)
S = {s: set(g.protein_id) for s, g in b.groupby("step_id")}
T = {"blm": [20, 34.3, 50, 75, 100, 157.9, 175.5, 250, 400, 500, 733.4],
     "xpb": [0, 100, 250, 400, 500, 733.4, 936, 1280.8],
     "rad16_ggr": [100, 157.9, 175.5, 250, 400, 500, 733.4, 935.9]}
SIB = {"blm": ["fancm", "srs2", "fbh1", "xpd", "rad5"],
       "xpb": ["xpd", "xpf", "rad16_ggr", "csb", "rad54", "rdh54", "rad5", "xpc"],
       "rad16_ggr": ["xpc", "rad7_ggr", "rad5", "csb", "rad54", "rdh54", "xpb", "xpd"]}
print("step\tfloor\trows\tgenomes\tshare\trows_per_genome(max)\tsibling overlap (proteins, pass 1 sets)")
for s, ts in T.items():
    x = a[a.step_id == s]
    for t in ts:
        y = x[x.score >= t]
        P = set(y.protein_id)
        ov = ", ".join(f"{k}={len(P & S[k])}" for k in SIB[s] if k in S)
        g = y.genome.nunique()
        mx = y.groupby("genome").size().max() if len(y) else 0
        print(f"{s}\t{t}\t{len(y)}\t{g}\t{g / 23376:.4f}\t{len(y) / max(1, g):.2f}({mx})\t{ov}")
print()
for s, old in {"blm": 733.4, "xpb": 1280.8, "rad16_ggr": 935.9}.items():
    x = a[a.step_id == s]
    y = x[x.score < old]
    only = len(set(y.genome) - set(x[x.score >= old].genome))
    print(s, "rows below old floor:", len(y), "genomes:", y.genome.nunique(), "genomes with a hit only below old floor:", only)
print()
for s, k in [("xpb", "rdh54"), ("xpb", "rad16_ggr"), ("xpb", "rad54"), ("xpb", "csb"), ("rad16_ggr", "rad5"), ("rad16_ggr", "xpb")]:
    x = a[(a.step_id == s) & (a.protein_id.isin(S[k]))]
    print(s, "vs", k, "shared rows", len(x), "score min/median/max on", s, "HMM", x.score.quantile([0, .5, 1]).round(1).tolist())
