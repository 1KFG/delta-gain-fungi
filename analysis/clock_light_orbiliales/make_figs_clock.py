#!/usr/bin/env python3
"""Figure 8: best-hit identity of 10 Neurospora crassa clock and light proteins in Arthrobotrys genomes and in group medians. Usage: run in this folder."""
import csv, statistics
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
rows = list(csv.DictReader(open("results/per_genome.tsv"), delimiter="\t"))
names = ["frq", "frh", "wc-1", "wc-2", "vvd", "phy-1", "phy-2", "cry", "phr", "nop-1"]
def parse(x):
    if not x: return None
    a, b = x.split("%/"); return float(a), float(b)
lab, ident, cov = [], [], []
for r in sorted([r for r in rows if r["group"] == "Arthrobotrys"], key=lambda r: (r["species"], r["strain"])):
    lab.append(f'{r["species"].replace("Arthrobotrys ", "A. ")} {r["strain"]}'); v = [parse(r[n]) for n in names]
    ident.append([x[0] if x else np.nan for x in v]); cov.append([x[1] if x else np.nan for x in v])
for grp, name in [("Orbiliomycetes_other", "other Orbiliomycetes (n=50), median"), ("control_Ncrassa", "N. crassa control (n=3)"), ("control_Anidulans", "A. nidulans control (n=3)"), ("control_Scerevisiae", "S. cerevisiae control (n=3)")]:
    rs = [r for r in rows if r["group"] == grp]; i, c = [], []
    for n in names:
        v = [parse(r[n]) for r in rs]; v = [x for x in v if x]
        i.append(statistics.median(x[0] for x in v) if v else np.nan); c.append(statistics.median(x[1] for x in v) if v else np.nan)
    lab.append(name); ident.append(i); cov.append(c)
M = np.array(ident); C = np.array(cov)
fig, ax = plt.subplots(figsize=(9, 8))
im = ax.imshow(M, cmap="viridis", vmin=20, vmax=100, aspect="auto")
ax.set_xticks(range(len(names))); ax.set_xticklabels([n.upper() for n in names], fontsize=8); ax.set_yticks(range(len(lab))); ax.set_yticklabels(lab, fontsize=7)
for i in range(M.shape[0]):
    for j in range(M.shape[1]):
        if np.isnan(M[i, j]): ax.text(j, i, "none", ha="center", va="center", fontsize=6, color="white")
        else: ax.text(j, i, f"{M[i, j]:.0f}" + ("*" if C[i, j] < 50 else ""), ha="center", va="center", fontsize=6.5, color="white" if M[i, j] < 60 else "black")
ax.axhline(16.5, color="white", lw=2)
cb = fig.colorbar(im, ax=ax, fraction=0.03); cb.set_label("best-hit identity to the N. crassa protein (%)")
fig.tight_layout()
for e in ("png", "pdf"): fig.savefig(f"figures/out/fig8_clock_light_identity.{e}", dpi=200)
with open("figures/out/fig8_clock_light_identity.csv", "w", newline="") as fh:
    w = csv.writer(fh); w.writerow(["row"] + [f"{n}_identity" for n in names] + [f"{n}_qcov" for n in names])
    for l, i, c in zip(lab, M, C): w.writerow([l] + ["" if np.isnan(x) else x for x in i] + ["" if np.isnan(x) else x for x in c])
print("ok")
