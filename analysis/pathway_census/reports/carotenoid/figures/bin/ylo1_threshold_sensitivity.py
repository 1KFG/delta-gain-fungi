#!/usr/bin/env python3.12
"""Percent of searched genomes per class with a ylo1 hit at several score thresholds. PROVISIONAL. Uses the heatmap table for the class set and genome counts,
the search candidates for scores. Does not change any cutoff. Writes a TSV. No BASH_SOURCE."""
import argparse, glob, importlib.util
from pathlib import Path
import pandas as pd
ap = argparse.ArgumentParser()
ap.add_argument("--report-script", required=True); ap.add_argument("--search-dir", required=True)
ap.add_argument("--genomes", required=True); ap.add_argument("--species", required=True)
ap.add_argument("--aliases", required=True); ap.add_argument("--heatmap-tsv", required=True)
ap.add_argument("--thresholds", default="480.5,640.7,720.75,961.05"); ap.add_argument("--out", required=True)
a = ap.parse_args()
sp = importlib.util.spec_from_file_location("fp", a.report_script); fp = importlib.util.module_from_spec(sp); sp.loader.exec_module(fp)
tax = fp.load_taxonomy(a.species)
al = pd.read_csv(a.aliases, sep="\t", dtype=str); alias = dict(zip(al.alias_prefix, al.locustag))
best = {}
for f in sorted(glob.glob(str(Path(a.search_dir) / "candidates.chunk*.tsv.zst"))):
    for r in fp.read_tsv(f):
        if r["step_id"] != "ylo1": continue
        g = r["protein_id"].split("_")[0]; g = alias.get(g, g)
        best[g] = max(best.get(g, 0.0), float(r["score"]))
h = pd.read_csv(a.heatmap_tsv, sep="\t"); h = h[(h.shown == 1) & (h.step == "ylo1")][["CLASS", "n_genomes"]]
loc = {r["locustag"] for r in fp.read_tsv(a.genomes) if r["has_proteins"].strip().lower() == "true"}
cls = {g: (tax[g]["CLASS"] or "(no label)") for g in loc if g in tax}
ths = [float(x) for x in a.thresholds.split(",")]
rows = []
for c, n in zip(h.CLASS, h.n_genomes):
    gs = [g for g, k in cls.items() if k == c]
    row = dict(CLASS=c, n_genomes=len(gs), n_heatmap=n)
    for t in ths:
        row[f"n_ge_{t}"] = sum(1 for g in gs if best.get(g, 0) >= t)
        row[f"pct_ge_{t}"] = round(100 * row[f"n_ge_{t}"] / len(gs), 1)
    rows.append(row)
o = pd.DataFrame(rows); o.to_csv(a.out, sep="\t", index=False)
print(o.to_string())
print("genomes with hit (all searched):", {t: sum(1 for g in loc if best.get(g, 0) >= t) for t in ths}, "of", len(loc))
print("proteins' best-score genomes total", len(best))
