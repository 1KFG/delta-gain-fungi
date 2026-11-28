#!/usr/bin/env python3
"""Figures for REGION_SUMMARIES.md from region_summaries/out/*.csv. Usage: make_figs_regions.py OUT_CSV_DIR FIG_DIR"""
import sys, csv, os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
src, fig = sys.argv[1], sys.argv[2]
os.makedirs(fig, exist_ok=True)
rd = lambda n: list(csv.DictReader(open(f"{src}/{n}.csv")))
# Fig 4: contig-edge share by class and by phylum (basal)
cl = rd("edge_by_class"); ph = [p for p in rd("edge_by_phylum") if p["phylum"] != "Ascomycota" and p["phylum"] != "Basidiomycota"]
labs = [f'{c["class"]} (n={int(c["regions"]):,})' for c in cl] + [f'{p["phylum"]} (n={int(p["regions"]):,})' for p in ph]
vals = [float(c["pct_edge"]) for c in cl] + [float(p["pct_edge"]) for p in ph]
fig1, ax = plt.subplots(figsize=(8, 6))
cols = ["#4f81bd"] * len(cl) + ["#c0504d"] * len(ph)
ax.barh(labs[::-1], vals[::-1], color=cols[::-1])
for i, v in enumerate(vals[::-1]): ax.text(v + 1, i, f"{v:.1f}", va="center", fontsize=7)
ax.axvline(39.0, color="k", ls="--", lw=0.8); ax.text(39.5, len(labs) - 0.6, "all regions 39.0%", fontsize=7)
ax.set_xlabel("% of regions on a contig edge"); ax.set_xlim(0, 105); ax.tick_params(axis="y", labelsize=7)
ax.spines[["top", "right"]].set_visible(False); fig1.tight_layout()
for e in ("png", "pdf"): fig1.savefig(f"{fig}/fig4_contig_edge_by_group.{e}", dpi=200)
# Fig 5: unannotated regions by product type
pr = rd("none_by_products")
fig2, axs = plt.subplots(1, 2, figsize=(10, 4.5))
axs[0].barh([p["products"] for p in pr][::-1], [int(p["none_regions"]) for p in pr][::-1], color="#7f7f7f")
axs[0].set_xlabel("unannotated regions (596,180 in all)"); axs[0].set_title("how many", fontsize=9)
axs[1].barh([p["products"] for p in pr][::-1], [float(p["pct_none"]) for p in pr][::-1], color="#4f81bd")
axs[1].set_xlabel("% of regions of that product type with no MIBiG hit"); axs[1].set_title("how large a share", fontsize=9); axs[1].set_yticklabels([])
for a in axs: a.spines[["top", "right"]].set_visible(False); a.tick_params(axis="y", labelsize=7)
fig2.tight_layout()
for e in ("png", "pdf"): fig2.savefig(f"{fig}/fig5_unannotated_by_product.{e}", dpi=200)
print("ok")
