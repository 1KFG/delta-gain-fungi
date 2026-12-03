#!/usr/bin/env python3
"""Figure 9 for REPORT.md: (a) longest chain of the 41 griseofulvin genomes with the anchor at 80% or more; (b) class counts of the chain test per cluster.
Usage: run in this folder (reads results/chain_by_genome.tsv.gz)."""
import csv, gzip, collections
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
rows = list(csv.DictReader(gzip.open("results/chain_by_genome.tsv.gz", "rt"), delimiter="\t"))
g = [r for r in rows if r["mibig"] == "BGC0000070" and float(r["anchor_pident"] or 0) >= 80]
fig, axs = plt.subplots(1, 2, figsize=(11, 4))
cnt = {k: collections.Counter() for k in ("yes", "no")}
for r in g: cnt[r["chain_has_anchor"]][int(r["longest_chain"])] += 1
xs = list(range(0, 18))
axs[0].bar(xs, [cnt["yes"][x] for x in xs], color="#4f81bd", label="longest chain contains the anchor")
axs[0].bar(xs, [cnt["no"][x] for x in xs], bottom=[cnt["yes"][x] for x in xs], color="#c0d0e8", label="chain does not contain the anchor")
axs[0].axvline(10.5, color="k", ls="--", lw=0.8); axs[0].text(10.7, max(sum(cnt[k][x] for k in cnt) for x in xs) * 0.9, "cluster-class\nminimum: 11", fontsize=8)
axs[0].set_xlabel("longest chain (proteins of the 21)"); axs[0].set_ylabel("genomes"); axs[0].set_title(f"griseofulvin, anchor 80% or more (n={len(g)})", fontsize=9)
axs[0].set_xticks(range(0, 18, 2)); axs[0].legend(frameon=False, fontsize=7)
order = [("BGC0000070", "griseofulvin"), ("BGC0000818", "notoamide"), ("BGC0001677", "mycophenolic acid")]
cls = ["cluster", "fragmented", "none_or_isolated"]; col = ["#4f81bd", "#c0d0e8", "#d9d9d9"]
tot = {b: collections.Counter(r["cls"] for r in rows if r["mibig"] == b) for b, _ in order}
bottom = [0, 0, 0]
for c, cc in zip(cls, col):
    vals = [100.0 * tot[b][c] / sum(tot[b].values()) for b, _ in order]
    axs[1].bar([f"{n}\n(n={sum(tot[b].values())})" for b, n in order], vals, bottom=bottom, color=cc, label=c)
    bottom = [x + y for x, y in zip(bottom, vals)]
axs[1].set_ylabel("% of genomes tested (anchor 60% or more)"); axs[1].legend(frameon=False, fontsize=7); axs[1].set_title("class of the chain test", fontsize=9)
for a in axs: a.spines[["top", "right"]].set_visible(False)
fig.tight_layout()
for e in ("png", "pdf"): fig.savefig(f"figures/out/fig9_griseofulvin_chain_and_classes.{e}", dpi=200)
with open("figures/out/fig9_griseofulvin_chain_and_classes.csv", "w", newline="") as fh:
    w = csv.writer(fh); w.writerow(["longest_chain", "griseofulvin_anchor_ge80_chain_has_anchor", "griseofulvin_anchor_ge80_chain_without_anchor"])
    for x in xs: w.writerow([x, cnt["yes"][x], cnt["no"][x]])
print("ok", len(g), {b: dict(tot[b]) for b, _ in order})
