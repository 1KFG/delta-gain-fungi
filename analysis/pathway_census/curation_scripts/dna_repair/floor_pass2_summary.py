#!/usr/bin/env python3
"""Summarise the floor pass 2 search (blm, xpb, rad16_ggr). PROVISIONAL. No presence or absence call.

Usage: floor_pass2_summary.py PASS2_DIR PASS1_DIR OUT_PREFIX
Reads candidates.chunk*.PROVISIONAL.tsv.zst of both runs. Pass 2 rows are at the run threshold.
Protein id prefix (before the first underscore) is the genome locus tag.
"""
import subprocess, sys, io, glob
import pandas as pd

p2, p1, out = sys.argv[1:4]
FLOOR_OLD = {"blm": 733.4, "xpb": 1280.8, "rad16_ggr": 935.9}
FLOOR_NEW = {"blm": 34.3, "xpb": 0.0, "rad16_ggr": 157.9}
EXTRA = {"rad16_ggr": [175.5]}  # sibling-reference variant


def load(d):
    parts = []
    for f in sorted(glob.glob(f"{d}/candidates.chunk*.PROVISIONAL.tsv.zst")):
        raw = subprocess.run(["zstd", "-dc", f], check=True, capture_output=True).stdout.decode()
        parts.append(pd.read_csv(io.StringIO(raw), sep="\t", comment="#"))
    return pd.concat(parts, ignore_index=True)


a = load(p2)
a["genome"] = a.protein_id.str.split("_").str[0]
b = load(p1)
b["genome"] = b.protein_id.str.split("_").str[0]
a.to_csv(f"{out}.rows.PROVISIONAL.tsv", sep="\t", index=False)
res = []
for s in FLOOR_OLD:
    x = a[a.step_id == s]
    old = x[x.score >= FLOOR_OLD[s]]
    levels = {"old_floor": FLOOR_OLD[s], "proposed_floor": FLOOR_NEW[s]}
    for i, v in enumerate(EXTRA.get(s, [])):
        levels[f"sibling_ref_floor_{v}"] = v
    for name, fl in levels.items():
        y = x[x.score >= fl]
        res.append(dict(step=s, level=name, floor=fl, rows=len(y), proteins=y.protein_id.nunique(),
                        genomes=y.genome.nunique(), share=round(y.genome.nunique() / 23376, 4),
                        median=y.score.median(), max_rows_one_genome=y.groupby("genome").size().max() if len(y) else 0))
    # check pass 1 rows reproduced
    p1x = b[b.step_id == s]
    res.append(dict(step=s, level="pass1_file", floor=FLOOR_OLD[s], rows=len(p1x), proteins=p1x.protein_id.nunique(),
                    genomes=p1x.genome.nunique(), share=round(p1x.genome.nunique() / 23376, 4)))
pd.DataFrame(res).to_csv(f"{out}.counts.PROVISIONAL.tsv", sep="\t", index=False)
print(pd.DataFrame(res).to_string())

# score histogram
bins = [0, 20, 30, 40, 50, 75, 100, 157.9, 175.5, 250, 400, 500, 733.4, 936, 1281, 1500, 2000, 1e9]
for s in FLOOR_OLD:
    x = a[a.step_id == s]
    h = pd.cut(x.score, bins, right=False).value_counts().sort_index()
    print("\n", s, "score histogram (rows)\n", h.to_string())

# overlap with pass-1 sibling steps (proteins), for rows at the proposed floor
sets = {s: set(g.protein_id) for s, g in b.groupby("step_id")}
rows = []
for s in FLOOR_OLD:
    x = a[(a.step_id == s) & (a.score >= FLOOR_NEW[s])]
    P = set(x.protein_id)
    below = set(x[x.score < FLOOR_OLD[s]].protein_id)
    for t, T in sorted(sets.items(), key=lambda kv: -len(P & kv[1])):
        n = len(P & T)
        if n == 0 or t == s:
            continue
        rows.append(dict(step=s, sibling=t, proteins_at_proposed_floor=len(P), shared_all=n,
                         shared_below_old_floor=len(below & T), sibling_proteins_pass1=len(T)))
pd.DataFrame(rows).to_csv(f"{out}.overlap.PROVISIONAL.tsv", sep="\t", index=False)
print(pd.DataFrame(rows).groupby("step").head(8).to_string())
