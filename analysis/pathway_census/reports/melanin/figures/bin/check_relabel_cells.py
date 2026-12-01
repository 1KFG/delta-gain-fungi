#!/usr/bin/env python3.12
"""Check the three redrawn heatmaps (2026-11-29 relabel). Run from analysis/pathway_census/reports. PROVISIONAL.
1. Cell counts against the HEAD version of each heatmap table (only mco_abr1 may differ in the melanin set; mycosporine and carotenoid none).
2. Melanin cells against the report-method table melanin/tables_mco_only/step_presence_by_class.tsv; mycosporine cells against mycosporine/figures/out/presence_by_class.tsv.
Prints a summary and exits 1 on an unexpected difference."""
import io
import subprocess
import sys

import pandas as pd

def old(p):
    return pd.read_csv(io.StringIO(subprocess.check_output(["git", "show", "HEAD:analysis/pathway_census/reports/" + p]).decode()), sep="\t")

bad_total = 0
for name, p, ok_steps in [("melanin", "melanin/figures/out/fig4_clade_step_heatmap_class.tsv", {"mco_abr1"}),
                          ("melanin_tree", "melanin/figures/out/fig4b_clade_step_heatmap_class_treeorder.tsv", {"mco_abr1"}),
                          ("mycosporine", "mycosporine/figures/out/fig_clade_step_heatmap_class.tsv", set()),
                          ("carotenoid", "carotenoid/figures/out/fig_clade_step_heatmap_class.tsv", set())]:
    o, n = old(p), pd.read_csv(p, sep="\t")
    m = o.merge(n, on=["CLASS", "step"], suffixes=("_o", "_n"))
    d = m[(m.n_with_o != m.n_with_n) | (m.n_genomes_o != m.n_genomes_n)]
    lab = m[m.label_o != m.label_n][["step", "label_o", "label_n"]].drop_duplicates().values.tolist()
    print(f"{name}: {len(m)} cells; count differences {len(d)} in {sorted(set(d.step))}; label changes {lab}")
    bad_total += int(not set(d.step) <= ok_steps)
t = pd.read_csv("melanin/tables_mco_only/step_presence_by_class.tsv", sep="\t")
h = pd.read_csv("melanin/figures/out/fig4_clade_step_heatmap_class.tsv", sep="\t")
h = h[h.shown == 1]
bad = sum(int(t[t.CLASS == r.CLASS].iloc[0][r.step]) != r.n_with for _, r in h.iterrows())
print(f"melanin: {len(h)} shown cells against the report-method table, mismatches {bad}")
pm = pd.read_csv("mycosporine/figures/out/presence_by_class.tsv", sep="\t")
h = pd.read_csv("mycosporine/figures/out/fig_clade_step_heatmap_class.tsv", sep="\t")
h = h[h.shown == 1]
col = {"ddgs": "ddgs_placed", "omt": "omt_placed", "atp_grasp_ligase": "atp_grasp_ligase_hit"}
badm = sum(int(pm[pm.group == r.CLASS].iloc[0][col[r.step]]) != r.n_with for _, r in h.iterrows())
print(f"mycosporine: {len(h)} shown cells against presence_by_class.tsv, mismatches {badm}")
sys.exit(1 if bad_total or bad or badm else 0)
