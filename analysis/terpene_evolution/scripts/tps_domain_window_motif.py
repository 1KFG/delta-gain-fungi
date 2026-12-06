#!/usr/bin/env python3
"""Motif screen inside the Terpene_syn domain window for candidates with no whole-protein motif.

Input:  results/_nomotif_terp_domains.tsv (gene_id, pfam_id, ali_from, ali_to, domain_i_evalue)
Output: results/tps_domain_window_motifs.tsv, results/tps_domain_window_summary.txt

Window = ali_from - 30 .. ali_to + 30 (clipped to the protein). Same PROPOSED regex screens as
tps_candidate_motif_check.py: DD..D (class I), ND..S...E (class I NSE-type), D.DD (class II).
Standard library only.
"""
import csv
import gzip
import os
from collections import Counter

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SEQDB = "/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/seqdb/genomes.tsv"
DOMS = os.path.join(ROOT, "results", "_nomotif_terp_domains.tsv")
OUT = os.path.join(ROOT, "results", "tps_domain_window_motifs.tsv")
SUM = os.path.join(ROOT, "results", "tps_domain_window_summary.txt")
MARGIN = 30

import re
DDXXD = re.compile(r"DD..D")
NDXXSXXXE = re.compile(r"ND..S...E")
DXDD = re.compile(r"D.DD")


def genome_of(gene_id):
    return gene_id.split("_")[0]


def proteome_paths():
    paths = {}
    with open(SEQDB) as fh:
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if len(p) >= 3:
                paths[p[0]] = p[2]
    return paths


def main():
    doms = list(csv.DictReader(open(DOMS), delimiter="\t"))
    by_gene = {}
    for d in doms:
        by_gene.setdefault(d["gene_id"], []).append((int(d["ali_from"]), int(d["ali_to"])))
    paths = proteome_paths()
    by_genome = {}
    for g in by_gene:
        by_genome.setdefault(genome_of(g), set()).add(g)

    seqs = {}
    for genome, ids in by_genome.items():
        p = paths.get(genome)
        if not p or not os.path.exists(p):
            continue
        with gzip.open(p, "rt") as fh:
            cur, buf = None, []
            for line in fh:
                if line.startswith(">"):
                    if cur in ids:
                        seqs[cur] = "".join(buf)
                    head = line[1:].split()[0]
                    cur = head[:-3] if head.endswith("-T1") else head
                    buf = []
                elif cur in ids:
                    buf.append(line.strip())
            if cur in ids:
                seqs[cur] = "".join(buf)

    rows = []
    for gid, windows in sorted(by_gene.items()):
        s = seqs.get(gid)
        if s is None:
            rows.append({"gene_id": gid, "window": "", "DDxxD": "", "NDxxSxxxE": "", "DxDD": "", "class_screen": "no_protein"})
            continue
        lo = max(1, min(a for a, _ in windows) - MARGIN)
        hi = min(len(s), max(b for _, b in windows) + MARGIN)
        w = s[lo - 1:hi]
        ddxxd = bool(DDXXD.search(w))
        ndxxs = bool(NDXXSXXXE.search(w))
        dxdd = bool(DXDD.search(w))
        if ddxxd or ndxxs:
            cls = "class_I_candidate"
        elif dxdd:
            cls = "class_II_candidate"
        else:
            cls = "no_motif_in_window"
        rows.append({"gene_id": gid, "window": f"{lo}-{hi}", "DDxxD": int(ddxxd), "NDxxSxxxE": int(ndxxs),
                     "DxDD": int(dxdd), "class_screen": cls})

    with open(OUT, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    c = Counter(r["class_screen"] for r in rows)
    with open(SUM, "w") as fh:
        fh.write(f"genes (no whole-protein motif, Terpene_syn domain): {len(rows)}\n")
        for k, v in c.most_common():
            fh.write(f"  {k}: {v}\n")
    print(open(SUM).read())


if __name__ == "__main__":
    main()
