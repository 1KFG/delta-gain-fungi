#!/usr/bin/env python3.12
"""Check the heatmap table against the carotenoid report's presence method (fig_presence_heatmap.py functions, read only).
Writes presence_by_class_report_method.tsv (class, n, step, n_with_report, n_with_heatmap, diff). PROVISIONAL. No BASH_SOURCE."""
import argparse, importlib.util, sys
from pathlib import Path
import pandas as pd
ap = argparse.ArgumentParser()
ap.add_argument("--report-script", required=True); ap.add_argument("--rd-results", required=True)
ap.add_argument("--pv-results", required=True); ap.add_argument("--genomes", required=True); ap.add_argument("--species", required=True)
ap.add_argument("--astax-search-dir", default=None, help="search folder whose astaxanthin_synthase hits replace the carotenoid_full ones (floor-300 run)")
ap.add_argument("--heatmap-tsv", required=True); ap.add_argument("--out", required=True)
a = ap.parse_args()
sp = importlib.util.spec_from_file_location("fp", a.report_script); fp = importlib.util.module_from_spec(sp); sp.loader.exec_module(fp)
R = Path(a.rd_results); P = {s: R / f"step5/carotenoid/{d}/assigned.PROVISIONAL.tsv" for s, d in dict(
    ggpp_synthase="ggpp_synthase", phytoene_synthase="phytoene_synthase_v2", lycopene_cyclase="lycopene_cyclase_v2", phytoene_desaturase="phytoene_desaturase",
    cart="cart", cars="cars_v2", tsp3="tsp3_v2", acaa="acaa", tsp2="tsp2", tdh="tdh_id80").items()}
tax = fp.load_taxonomy(a.species)
loc = [r["locustag"] for r in fp.read_tsv(a.genomes) if r["has_proteins"].strip().lower() == "true"]
hits = fp.hits_by_step(R / "search/carotenoid_full")
if a.astax_search_dir:
    hits["astaxanthin_synthase"] = fp.hits_by_step(a.astax_search_dir)["astaxanthin_synthase"]
variants = {"report_files": dict(P), "pv_oldtree_ggpp": {**P, "ggpp_synthase": Path(a.pv_results) / "step5/pigment_v2/ggpp_synthase/oldtree/assigned.PROVISIONAL.tsv"}}
steps = list(P) + ["ylo1", "crtr", "astaxanthin_synthase"]
h = pd.read_csv(a.heatmap_tsv, sep="\t"); h = h[h.shown == 1]
out = []
for vn, pp in variants.items():
    calls = dict(hits); calls.update({s: fp.placed_genomes(p) for s, p in pp.items()})
    rows = pd.DataFrame(fp.presence_table(loc, tax, calls, steps))
    rows["CLASS"] = rows.CLASS.replace("", "(no label)")
    g = rows.groupby("CLASS")[steps].sum().reset_index().melt(id_vars="CLASS", var_name="step", value_name="n_report")
    g["variant"] = vn
    out.append(g)
o = pd.concat(out).merge(h[["CLASS", "step", "n_genomes", "n_with"]], on=["CLASS", "step"])
o["diff"] = o.n_with - o.n_report
o.to_csv(a.out, sep="\t", index=False)
for vn, g in o.groupby("variant"):
    bad = g[g["diff"] != 0]
    print(vn, "cells", len(g), "mismatch", len(bad), sorted(set(bad.step)))
