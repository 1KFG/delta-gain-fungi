#!/usr/bin/env python3.12
"""Candidate rows and extraction before/after for the 7 trees (2026-11-28). usage: extract_diff.py <out tsv>
before = original run (pigment_replace/<tree>/old), 1127 = re-extraction of 2026-11-27 (pigment_replace/<tree>, seqdb fallback for rewritten files), v2 = this run (merged candidate set, current files, no fallback)."""
import csv, json, sys
from pathlib import Path
R = Path("results/step5")
def fa(p):
    d, n, b = {}, None, []
    for l in open(p):
        if l.startswith(">"):
            if n: d[n] = "".join(b)
            n, b = l[1:].split()[0], []
        else: b.append(l.strip())
    if n: d[n] = "".join(b)
    return d
def nrows(p): return sum(1 for _ in open(p)) - 1
def fails(p): return sum(1 for _ in open(p)) - 1
with open(sys.argv[1], "w") as fo:
    fo.write("tree\trows_before\trows_v2\tdomains_before\tdomains_1127\tdomains_v2\tfailures_before\tfailures_1127\tfailures_v2\tseqdb_fallback_genomes_1127\tseqdb_fallback_genomes_v2\tv2_vs_before_diff_seq\tv2_vs_before_only_new\tv2_vs_before_only_old\tv2_vs_1127_diff_seq\tv2_vs_1127_only_new\tv2_vs_1127_only_old\n")
    for t in "ggpp_synthase astaxanthin_synthase hppd_v2 tyrosinase_v2 ddgs omt_v2 ayg1".split():
        o, m, n = R / "pigment_replace" / t / "old", R / "pigment_replace" / t, R / "pigment_v2" / t
        a, b, c = fa(o / "domains.faa"), fa(m / "domains.faa"), fa(n / "domains.faa")
        js = json.load(open(m / "extract_summary.json")); jn = json.load(open(n / "extract_summary.json"))
        def d(x, y): return (sum(1 for k in set(x) & set(y) if x[k] != y[k]), len(set(y) - set(x)), len(set(x) - set(y)))
        fo.write("\t".join(map(str, [t, nrows(o / "candidates_step.tsv"), nrows(n / "candidates_step.tsv"), len(a), len(b), len(c), fails(o / "extract_failures.tsv"), fails(m / "extract_failures.tsv"), fails(n / "extract_failures.tsv"),
                 js.get("genomes_seqdb_fallback", ""), jn.get("genomes_seqdb_fallback", ""), *d(a, c), *d(b, c)])) + "\n")
