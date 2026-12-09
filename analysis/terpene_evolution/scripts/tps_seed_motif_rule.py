#!/usr/bin/env python3
"""Seed-derived motif rule for class I TPS (Terpene_syn_C_2 profile), and its application to candidates.

Seeds: UniProt reviewed fungal EC 4.2.3.* sequences (refs/seed/fungal_tps_reviewed_ec4232.fasta),
aligned to the profile with hmmalign (refs/hmm_work/seed_Terpene_syn_C_2.a2m, written by the
step-1 commands in the session; regenerate with hmmalign if missing).
Well-covered seed = profile coverage >= 0.5.

Rule derived from the seeds: DD at profile nodes 10-11, with D or E at node 14 (DDxx[DE]).
Among 124 well-covered seeds, 60 have DD at 10-11; of these 47 have D and 11 have E at node 14.
Total passing: 58 of 124. The fixed DDxxD rule passed 41.

Output: results/tps_seed_rule_check.tsv (class I regex candidates, residues at nodes 10-14)
Limits: the seeds are EC-annotated, not product-verified. Coverage is profile coverage (see PLAN).
"""
import csv
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import tps_hmm_column_check as hc  # noqa: E402

ROOT = hc.ROOT
A2M = os.path.join(ROOT, "refs", "hmm_work", "Terpene_syn_C_2.a2m")
SEED_A2M = os.path.join(ROOT, "refs", "hmm_work", "seed_Terpene_syn_C_2.a2m")
OUT = os.path.join(ROOT, "results", "tps_seed_rule_check.tsv")


def passes(a):
    r = a[9:14]  # profile nodes 10-14
    return r, (len(r) == 5 and r[0] == "D" and r[1] == "D" and r[4] in ("D", "E"))


def main():
    aln = hc.parse_a2m(A2M)
    L = len(next(iter(aln.values())))
    seed = hc.parse_a2m(SEED_A2M)
    well = {g: a for g, a in seed.items() if sum(c.isupper() for c in a) / L >= 0.5}
    n_pass = sum(passes(a)[1] for a in well.values())
    print(f"seeds well-covered: {len(well)}; pass DDxx[DE] at node 10: {n_pass}")
    rows = []
    for r in csv.DictReader(open(os.path.join(ROOT, "results", "tps_candidate_motifs.tsv")), delimiter="\t"):
        if r["class_screen"] != "class_I_candidate":
            continue
        g = r["gene_id"]
        a = aln.get(g)
        if a is None:
            rows.append({"gene_id": g, "aa_len": r["aa_len"], "nodes_10_14": "", "coverage": "", "passes": "not_aligned"})
            continue
        res, ok = passes(a)
        cov = sum(c.isupper() for c in a) / L
        rows.append({"gene_id": g, "aa_len": r["aa_len"], "nodes_10_14": "".join(res),
                     "coverage": round(cov, 2), "passes": ok})
    with open(OUT, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    hits = [r for r in rows if r["passes"] is True]
    print(f"class I regex candidates: {len(rows)}; pass: {len(hits)}")
    for r in hits:
        print(" ", r["gene_id"], r["nodes_10_14"], r["coverage"], r["aa_len"])


if __name__ == "__main__":
    main()
