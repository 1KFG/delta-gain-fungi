#!/usr/bin/env python3.12
"""Heatmap of the laccase-family step by taxonomic order (PROVISIONAL, 2026-12-02). Run from analysis/pathway_census:
  /usr/bin/python3.12 candidate_search/laccase/fig_laccase_heatmap.py [--min-n 20]
Rows: orders with at least --min-n searched genomes (searched = genomes of results/manifests/chunk_manifest.size4000.tsv.zst; taxonomy from BFD species.parquet).
Panel A: fraction of the order's genomes by number of TARGET proteins (assigned = placed in the target of the laccase_agaricomycotina tree).
Panel B: the same for candidates that are NOT in the target (other side, unassigned or outgroup side of the tree).
Inputs: results/step5/melanin_laccase/laccase_agaricomycotina/assigned.PROVISIONAL.tsv; candidates of results/search/melanin_laccase_full/.
Outputs: candidate_search/laccase/tables/heatmap_by_order.tsv, candidate_search/laccase/figures/laccase_heatmap_by_order.{png,svg,pdf}."""
import argparse, subprocess, io
from pathlib import Path
import duckdb, pandas as pd, numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

ap = argparse.ArgumentParser(); ap.add_argument("--min-n", type=int, default=20)
ap.add_argument("--species", default="/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/tables/species.parquet")
a = ap.parse_args()
R = Path("results"); OUT = Path("candidate_search/laccase"); (OUT / "figures").mkdir(exist_ok=True)
zs = lambda p: pd.read_csv(io.StringIO(subprocess.run(["zstd", "-dc", str(p)], capture_output=True, text=True, check=True).stdout), sep="\t", comment="#")
man = zs(R / "manifests/chunk_manifest.size4000.tsv.zst")[["locustag"]].drop_duplicates()
cand = pd.concat([zs(p)[["protein_id"]] for p in sorted((R / "search/melanin_laccase_full").glob("candidates.chunk*.PROVISIONAL.tsv.zst"))])
tgt = set(pd.read_csv(R / "step5/melanin_laccase/laccase_agaricomycotina/assigned.PROVISIONAL.tsv", sep="\t", comment="#").query("label=='assigned'").protein_id)
cand["target"] = cand.protein_id.isin(tgt); cand["locustag"] = cand.protein_id.str.split("_").str[0]
assert cand.target.sum() == len(tgt) == 18725, (cand.target.sum(), len(tgt))
per = cand.groupby("locustag").agg(n_target=("target", "sum"), n_other=("target", lambda s: (~s).sum()))
sp = duckdb.connect().execute(f"SELECT LOCUSTAG locustag, PHYLUM phylum, CLASS cls, \"ORDER\" ord FROM read_parquet('{a.species}')").df()
g = man.merge(sp, on="locustag", how="left").merge(per, left_on="locustag", right_index=True, how="left").fillna({"n_target": 0, "n_other": 0})
for c in ("phylum", "cls", "ord"): g[c] = g[c].fillna("")
bins = [("0", 0, 0), ("1", 1, 1), ("2", 2, 2), ("3-4", 3, 4), ("5-9", 5, 9), ("10+", 10, 10**9)]
rows = []
for (ph, cl, od), d in g.groupby(["phylum", "cls", "ord"]):
    if len(d) < a.min_n: continue
    r = dict(phylum=ph, cls=cl, order=od, genomes=len(d), genomes_target=int((d.n_target > 0).sum()), target_proteins=int(d.n_target.sum()),
             genomes_other=int((d.n_other > 0).sum()), other_proteins=int(d.n_other.sum()))
    for k, nm in (("n_target", "t"), ("n_other", "o")):
        for lab, lo, hi in bins: r[f"{nm}_{lab}"] = round(float(((d[k] >= lo) & (d[k] <= hi)).mean()), 4)
    rows.append(r)
T = pd.DataFrame(rows).sort_values(["phylum", "target_proteins", "genomes"], ascending=[True, False, False]).reset_index(drop=True)
T.to_csv(OUT / "tables/heatmap_by_order.tsv", sep="\t", index=False)
lab = [f"{r.order or '(no order)'}  [{r.cls or 'no class'}]  n={r.genomes}" for r in T.itertuples()]
fig, ax = plt.subplots(1, 2, figsize=(10, 0.24 * len(T) + 2.2), sharey=True, layout="constrained")
for i, (nm, title) in enumerate((("t", "A. Target proteins per genome"), ("o", "B. Other candidates per genome (not target)"))):
    m = T[[f"{nm}_{b[0]}" for b in bins]].to_numpy()
    im = ax[i].imshow(m, cmap="viridis", vmin=0, vmax=1, aspect="auto")
    ax[i].set_xticks(range(len(bins))); ax[i].set_xticklabels([b[0] for b in bins]); ax[i].set_xlabel("proteins per genome")
    ax[i].set_title(title, fontsize=9)
    for y in range(m.shape[0]):
        for x in range(m.shape[1]):
            if m[y, x] >= 0.05: ax[i].text(x, y, f"{m[y,x]*100:.0f}", ha="center", va="center", fontsize=6, color="white" if m[y, x] < 0.6 else "black")
    prev = None
    for y, ph in enumerate(T.phylum):
        if prev is not None and ph != prev: ax[i].axhline(y - 0.5, color="white", lw=2)
        prev = ph
ax[0].set_yticks(range(len(T))); ax[0].set_yticklabels(lab, fontsize=6.5)
fig.colorbar(im, ax=ax, fraction=0.03, pad=0.02, label="fraction of genomes of the order")
fig.suptitle("laccase_agaricomycotina: genomes by number of proteins, per order (orders with at least %d searched genomes)" % a.min_n, fontsize=9)
for ext in ("png", "svg", "pdf"): fig.savefig(OUT / f"figures/laccase_heatmap_by_order.{ext}", dpi=200, bbox_inches="tight")
print(len(T), "orders;", int(T.genomes.sum()), "genomes shown of", len(g), "searched;", "unmapped to taxonomy:", int((g.phylum == "").sum()))
print(T[T.target_proteins > 0][["phylum", "cls", "order", "genomes", "genomes_target", "target_proteins"]].to_string())
