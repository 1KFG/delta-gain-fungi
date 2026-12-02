#!/usr/bin/env python3
"""Figure 7 for REPORT.md: MIBiG-seed genomes against protein-search carriers per cluster. Usage: make_figs_validated.py (run in this folder)"""
import csv
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
ctl = {r["mibig"]: r for r in csv.DictReader(open("results/controls_vs_mibig_seeds.tsv"), delimiter="\t")}
sm = list(csv.DictReader(open("results/cluster_summary_by_cluster.tsv"), delimiter="\t"))
lab = [f'{r["compounds"].split(" (")[0][:26]}\n{r["mibig"]}' for r in sm]
seeds = [int(ctl[r["mibig"]]["genomes_with_mibig_hit_ge50"]) if r["mibig"] in ctl else 0 for r in sm]
clu = [int(r["n_cluster"]) for r in sm]; frag = [int(r["n_fragmented"]) for r in sm]
x = range(len(sm)); w = 0.27
fig, ax = plt.subplots(figsize=(11, 4.6))
ax.bar([i - w for i in x], seeds, w, label="genomes with a MIBiG hit of similarity 50 or more (v5)", color="#7f7f7f")
ax.bar(list(x), clu, w, label="protein search: class cluster", color="#4f81bd")
ax.bar([i + w for i in x], frag, w, label="protein search: class fragmented", color="#c0d0e8")
ax.set_yscale("symlog", linthresh=1); ax.set_ylabel("genomes of the 67 (symlog)")
ax.set_xticks(list(x)); ax.set_xticklabels(lab, rotation=60, ha="right", fontsize=7)
ax.legend(frameon=False, fontsize=8); ax.spines[["top", "right"]].set_visible(False)
fig.tight_layout()
for e in ("png", "pdf"): fig.savefig(f"figures/out/fig7_validated_clusters_vs_mibig_seeds.{e}", dpi=200)
with open("figures/out/fig7_validated_clusters_vs_mibig_seeds.csv", "w", newline="") as fh:
    w2 = csv.writer(fh); w2.writerow(["mibig", "compounds", "mibig_seed_genomes", "protein_cluster_genomes", "protein_fragmented_genomes"])
    for r, s, c, f in zip(sm, seeds, clu, frag): w2.writerow([r["mibig"], r["compounds"], s, c, f])
print("ok")
