#!/usr/bin/env python3
"""Figures for analysis/bgc_subset/REPORT.md.
Usage: make_figs.py V5_DIR OUTDIR
V5_DIR = antismash_v5_20261127 folder (genomes_v5.tsv.gz, regions_v5.tsv.gz). Timing values for fig 1 are the
MEASURED values of FINDINGS.md sections 5 and 12 (typed in below; the source tables are in that file).
Writes PNG and PDF, and the plotted numbers as CSV."""
import sys, os, csv
import duckdb
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator, FuncFormatter

v5, out = sys.argv[1], sys.argv[2]
os.makedirs(out, exist_ok=True)
C = {"with": "#c0504d", "without": "#4f81bd", "grey": "#7f7f7f"}

# ---- Fig 1: wall time with / without --cb-general, 7 genomes (FINDINGS 5 and 12)
rows = [("A. fumigatus A1163", 881, 233), ("A. niger CICC 2151", 3896, 562), ("N. sphaerica CBS 166.26", 4308, 807),
        ("B. adeninivorans (yeast)", 144, 82), ("D. hansenii (yeast)", 247, 86),
        ("F. filiformis (basidio.)", 787, 291), ("M. hiemalis (Mucoro.)", 437, 147)]
with open(f"{out}/fig1_cbgeneral_time.csv", "w", newline="") as fh:
    w = csv.writer(fh); w.writerow(["genome", "wall_s_with_cb_general", "wall_s_without", "speedup"])
    for g, a, b in rows: w.writerow([g, a, b, round(a / b, 1)])
fig, ax = plt.subplots(figsize=(8, 4.2))
x = range(len(rows)); wd = 0.38
ax.bar([i - wd / 2 for i in x], [r[1] for r in rows], wd, label="with --cb-general", color=C["with"])
ax.bar([i + wd / 2 for i in x], [r[2] for r in rows], wd, label="without", color=C["without"])
for i, r in enumerate(rows): ax.text(i + wd / 2, r[2] * 1.15, f"{r[1] / r[2]:.1f}x", ha="center", fontsize=8)
ax.set_yscale("log"); ax.set_ylabel("wall time (s, 8 CPUs, log scale)")
ax.set_xticks(list(x)); ax.set_xticklabels([r[0] for r in rows], rotation=30, ha="right", fontsize=8)
ax.legend(frameon=False); ax.spines[["top", "right"]].set_visible(False)
fig.tight_layout(); [fig.savefig(f"{out}/fig1_cbgeneral_time.{e}", dpi=200) for e in ("png", "pdf")]; plt.close(fig)

# ---- Fig 2: v5 regions per genome by phylum
c = duckdb.connect()
g = f"read_csv('{v5}/genomes_v5.tsv.gz',delim='\t',header=true,sample_size=-1)"
d = c.execute(f"select phylum, n_regions_table n from {g} where run_status='ok' and phylum is not null").fetchall()
by = {}
for p, n in d: by.setdefault(p, []).append(n)
top = sorted(by, key=lambda p: -len(by[p]))[:8]
with open(f"{out}/fig2_regions_per_genome_by_phylum.csv", "w", newline="") as fh:
    w = csv.writer(fh); w.writerow(["phylum", "n_genomes", "median_regions", "mean_regions", "max_regions"])
    for p in top:
        v = sorted(by[p]); w.writerow([p, len(v), v[len(v) // 2], round(sum(v) / len(v), 1), v[-1]])
fig, ax = plt.subplots(figsize=(8, 4.2))
ax.boxplot([by[p] for p in top], vert=True, showfliers=False, whis=(5, 95), patch_artist=True,
           boxprops=dict(facecolor="#dbe5f1"), medianprops=dict(color="k"))
ax.set_xticks(range(1, len(top) + 1)); ax.set_xticklabels([f"{p}\n(n={len(by[p]):,})" for p in top], fontsize=7)
ax.set_ylabel("antiSMASH regions per genome"); ax.spines[["top", "right"]].set_visible(False)
fig.tight_layout(); [fig.savefig(f"{out}/fig2_regions_per_genome_by_phylum.{e}", dpi=200) for e in ("png", "pdf")]; plt.close(fig)

# ---- Fig 3: v5 evidence class composition and top product types
r = f"read_csv('{v5}/regions_v5.tsv.gz',delim='\t',header=true,sample_size=-1)"
ec = c.execute(f"select evidence_class, count(*) from {r} group by 1 order by 2 desc").fetchall()
pr = c.execute(f"select split_part(products,';',1), count(*) from {r} group by 1 order by 2 desc limit 10").fetchall()
for name, tab in (("fig3a_evidence_class", ec), ("fig3b_top_products", pr)):
    with open(f"{out}/{name}.csv", "w", newline="") as fh:
        w = csv.writer(fh); w.writerow(["label", "n_regions"]); w.writerows(tab)
fig, axs = plt.subplots(1, 2, figsize=(10, 4))
axs[0].barh([e[0] for e in ec][::-1], [e[1] for e in ec][::-1], color=C["without"])
for i, e in enumerate(ec[::-1]): axs[0].text(e[1], i, f" {e[1]:,}", va="center", fontsize=8)
axs[0].set_xlabel("regions (840,295 in all)"); axs[0].set_xlim(0, 760000); axs[0].set_title("evidence class of best MIBiG hit", fontsize=9)
axs[1].barh([p[0] for p in pr][::-1], [p[1] for p in pr][::-1], color=C["grey"])
for i, p in enumerate(pr[::-1]): axs[1].text(p[1], i, f" {p[1]:,}", va="center", fontsize=8)
axs[1].set_xlabel("regions"); axs[1].set_xlim(0, 300000); axs[1].set_title("first product type of the region", fontsize=9)
for a in axs:
    a.spines[["top", "right"]].set_visible(False); a.xaxis.set_major_locator(MaxNLocator(4)); a.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{int(v):,}"))
fig.tight_layout(); [fig.savefig(f"{out}/fig3_v5_classes_and_products.{e}", dpi=200) for e in ("png", "pdf")]; plt.close(fig)
print("ok")
