#!/usr/bin/env python3
"""Nearest reviewed seeds and candidates for each TPS lead, from the focused ML tree (no bootstrap support).

Input: results/phylo/tps_focused.treefile, refs/phylo/tps_focused_labels.tsv
Output: results/phylo/lead_placement.tsv (lead, nearest 10 tips by patristic distance, with source/class/name)
"""
import csv
import os
from Bio import Phylo

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
TREE = os.path.join(ROOT, "results", "phylo", "tps_focused.treefile")
LABELS = os.path.join(ROOT, "refs", "phylo", "tps_focused_labels.tsv")
OUT = os.path.join(ROOT, "results", "phylo", "lead_placement.tsv")
LEADS = ["F9AA3594_007059", "FE07DE89_001247", "F1A56572_007291", "F030C0CF_010588", "F761510C_008657"]


def main():
    tree = Phylo.read(TREE, "newick")
    lab = {r["id"]: r for r in csv.DictReader(open(LABELS), delimiter="\t")}
    tips = {t.name: t for t in tree.get_terminals()}
    rows = []
    for lead in LEADS:
        if lead not in tips:
            print("missing", lead)
            continue
        d = []
        for name, t in tips.items():
            if name == lead:
                continue
            d.append((tree.distance(tips[lead], t), name))
        d.sort()
        for rank, (dist, name) in enumerate(d[:10], 1):
            r = lab.get(name, {})
            mrca = tree.common_ancestor(tips[lead], tips[name])
            sup = mrca.confidence if mrca.confidence is not None else ""
            rows.append([lead, rank, name, round(dist, 4), sup, r.get("source", ""), r.get("class", ""), r.get("name", "")])
    with open(OUT, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["lead", "rank", "tip", "patristic", "support_mrca", "source", "class", "name"])
        w.writerows(rows)
    for r in rows:
        if r[1] <= 3:  # rank column
            print(r)


if __name__ == "__main__":
    main()
