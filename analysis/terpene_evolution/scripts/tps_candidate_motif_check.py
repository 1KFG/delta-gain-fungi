#!/usr/bin/env python3
"""Motif screen for the terpene-specific Pfam candidates outside terpene regions.

Input:  results/tps_candidates_outside_terpene_regions.tsv (from pfam_vs_antismash_terpene.sql)
Output: results/tps_candidate_motifs.tsv (one row per candidate gene)
        results/tps_candidate_motifs_summary.txt

Motif screens (PROPOSED regex; a screen, not a position-specific alignment):
  class I  DDxxD          regex  DD..D
  class I  NDxxSxxxE      regex  ND..S...E   (NSE/DTE-type; the DTE variant is not screened)
  class II DxDD           regex  D.DD
A random protein of 400 aa matches DDxxD by chance in roughly 5% of cases, so a hit is a lead,
not a call. Each gene also records its genome's v5 region count and whether the genome has
any v5 region.

Standard library only. Reads gzipped proteomes.
"""
import csv
import gzip
import os
import re
from collections import Counter, defaultdict

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))  # analysis/terpene_evolution
RUNS = "/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs"
SEQDB = os.path.join(RUNS, "seqdb", "genomes.tsv")
CAND = os.path.join(ROOT, "results", "tps_candidates_outside_terpene_regions.tsv")
OUT = os.path.join(ROOT, "results", "tps_candidate_motifs.tsv")
SUM = os.path.join(ROOT, "results", "tps_candidate_motifs_summary.txt")

DDXXD = re.compile(r"DD..D")
NDXXSXXXE = re.compile(r"ND..S...E")
DXDD = re.compile(r"D.DD")


def proteome_path(genome):
    with open(SEQDB) as fh:
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if parts[0] == genome and len(parts) >= 3:
                return parts[2]
    return None


def main():
    cands = list(csv.DictReader(open(CAND), delimiter="\t"))
    want = defaultdict(set)
    for c in cands:
        want[c["genome"]].add(c["gene_id"])

    seqs = {}
    missing_genome = []
    for g, ids in want.items():
        path = proteome_path(g)
        if not path or not os.path.exists(path):
            missing_genome.append(g)
            continue
        with gzip.open(path, "rt") as fh:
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

    genes = {}
    for c in cands:
        genes.setdefault(c["gene_id"], {"genome": c["genome"], "pfams": set(), "n_regions_v5": c["n_regions_v5"]})
        genes[c["gene_id"]]["pfams"].add(c["pfam_id"])

    rows = []
    for gid, info in sorted(genes.items()):
        s = seqs.get(gid)
        if s is None:
            rows.append({"gene_id": gid, "genome": info["genome"], "pfams": ";".join(sorted(info["pfams"])),
                         "aa_len": "", "DDxxD": "", "NDxxSxxxE": "", "DxDD": "", "class_screen": "no_protein",
                         "genome_v5_regions": info["n_regions_v5"]})
            continue
        ddxxd = bool(DDXXD.search(s))
        ndxxs = bool(NDXXSXXXE.search(s))
        dxdd = bool(DXDD.search(s))
        if ddxxd or ndxxs:
            cls = "class_I_candidate"
        elif dxdd:
            cls = "class_II_candidate"
        else:
            cls = "no_motif"
        rows.append({"gene_id": gid, "genome": info["genome"], "pfams": ";".join(sorted(info["pfams"])),
                     "aa_len": len(s), "DDxxD": int(ddxxd), "NDxxSxxxE": int(ndxxs), "DxDD": int(dxdd),
                     "class_screen": cls, "genome_v5_regions": info["n_regions_v5"]})

    with open(OUT, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(rows)

    cls_counts = Counter(r["class_screen"] for r in rows)
    zero_region = sum(1 for r in rows if str(r["genome_v5_regions"]) == "0")
    with open(SUM, "w") as fh:
        fh.write(f"candidate genes: {len(rows)} in {len(want)} genomes\n")
        fh.write(f"genomes without a proteome path: {len(missing_genome)}\n")
        for k, v in cls_counts.most_common():
            fh.write(f"  {k}: {v}\n")
        fh.write(f"candidate genes in genomes with 0 v5 regions: {zero_region}\n")
    print(open(SUM).read())


if __name__ == "__main__":
    main()
