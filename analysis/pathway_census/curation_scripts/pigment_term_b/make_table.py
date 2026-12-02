#!/usr/bin/env python3.12
"""Combine term (a), (b), median Jaccard and (c) into one table and a label (2026-11-29). PROVISIONAL.
usage: make_table.py --root <analysis/pathway_census> --out <tsv>
Rule (owner): target if (a) target share of leaves <= 0.90, (b) best-tree target in >= 80% of the bootstrap trees, (c) exclusive share >= 0.5; else family present.
Owner exceptions: phytoene_synthase_v2, lycopene_cyclase_v2, cars_v2, tsp3_v2 keep target regardless of (c); PKS steps stay target (full-length tree, not run here)."""
import argparse, csv, json
from pathlib import Path
ap = argparse.ArgumentParser(); ap.add_argument("--root", required=True); ap.add_argument("--out", required=True); a = ap.parse_args()
R = Path(a.root) / "results/step5/pigment_term_b"
c = {r["step"]: r for r in csv.DictReader(open(R / "pigment_term_c_summary.tsv"), delimiter="\t")}
steps = [("phytoene_synthase_v2", "phytoene_synthase_v2"), ("phytoene_desaturase", "phytoene_desaturase"), ("lycopene_cyclase_v2", "lycopene_cyclase_v2"),
         ("cart", "cart"), ("cars_v2", "cars_v2"), ("tsp3_v2", "tsp3_v2"), ("acaa", "acaa"), ("tsp2", "tsp2"), ("tdh_id80", "tdh_id80"),
         ("ayg1", "ayg1"), ("dhn_reductase_tree", "t4hn_reductase"), ("dhn_reductase_tree", "t3hn_reductase"),
         ("scytalone_dehydratase_v2", "scytalone_dehydratase_v2_allplace"), ("laccase_abr2", "laccase_abr2"), ("mco_abr1", "mco_abr1"),
         ("tyrosinase_v2", "tyrosinase_v2_allplace"), ("laccase_diphenol_v2", "laccase_diphenol_v2_allplace"), ("aspulvinone_e_synthase", "aspulvinone_e_synthase"),
         ("asp_melanin_tyrosinase", "asp_melanin_tyrosinase"), ("ddgs_stored", "ddgs_stored")]
cname = {"ddgs_stored": "ddgs_allplace"}  # same stored tree and target as ddgs_allplace (identical tree, alignment, clade_members md5)
keep_c = {"phytoene_synthase_v2", "lycopene_cyclase_v2", "cars_v2", "tsp3_v2"}
cols = ["step", "rule", "leaves", "target_leaves", "term_a_share", "bootstrap_trees", "trees_with_target", "trees_exact_target", "term_b_fraction",
        "median_jaccard_with_target", "median_jaccard_missing_as_0", "term_c_exclusive_share", "a_ok", "b_ok", "c_ok", "label_rule", "label_owner_exceptions", "label_now"]
rows = []
for g, s in steps:
    p = R / g / "term_b.json"
    d = json.load(open(p))["steps"][s] if p.exists() else None
    cr = c[cname.get(s, s)]; n = json.load(open(p))["bootstrap_trees"] if p.exists() else 0
    if d is None or "term_b_fraction" not in d:
        rows.append([s, "", "", "", "", n, "", "", "NOT RUN", "", "", cr["exclusive_share_all_pigment"], "", "", "", "", "", cr["label_now"]]); continue
    ok_a = d["target_share_of_leaves"] <= 0.90; ok_b = d["term_b_fraction"] >= 0.80; ok_c = float(cr["exclusive_share_all_pigment"]) >= 0.5
    lab = "target" if (ok_a and ok_b and ok_c) else "family present"
    lab2 = "target" if (ok_a and ok_b and (ok_c or s in keep_c)) else "family present"
    rows.append([s, d["rule"], d["leaves"], d["best_target"], d["target_share_of_leaves"], n, d["trees_with_target"], d["trees_exact_target"], d["term_b_fraction"],
                 d["median_jaccard_trees_with_target"], d["median_jaccard_missing_as_0"], cr["exclusive_share_all_pigment"], ok_a, ok_b, ok_c, lab, lab2, cr["label_now"]])
with open(a.out, "w") as fh:
    w = csv.writer(fh, delimiter="\t", lineterminator="\n"); w.writerow(cols); w.writerows(rows)
for r in rows: print("\t".join(map(str, r)))
