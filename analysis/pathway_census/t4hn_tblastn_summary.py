#!/usr/bin/env python3.12
"""Summarise the t4hn_reductase tblastn hits (job 32750784) per genome.

Input : results/t4hn_tblastn/hits/<locustag>.tsv (outfmt 6: qseqid sseqid pident length qlen qstart qend sstart send evalue bitscore)
        results/t4hn_tblastn/manifest.tsv (genomes searched)
Output: results/t4hn_tblastn/summary.tsv
        one row per genome: n_queries_with_hit, best pident and query coverage over all hits, best query and scaffold,
        and n_hits_pass = hits with pident >= 40 and query coverage >= 50 (coverage = query span (qend - qstart + 1) / qlen).
Labels: MEASURED (computed here). Hits are NOT gene calls: a hit without a called protein is a candidate for a missed gene model only.
"""
import csv
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parent / "results" / "t4hn_tblastn"
PASS_ID, PASS_COV = 40.0, 50.0


def main():
    genomes = [r["locustag"] for r in csv.DictReader(open(ROOT / "manifest.tsv"), delimiter="\t")]
    rows = []
    for gid in genomes:
        f = ROOT / "hits" / f"{gid}.tsv"
        if not f.exists():
            rows.append([gid, "NOT_RUN"] + [""] * 7)
            continue
        hits = []
        if f.stat().st_size:
            for line in open(f):
                p = line.rstrip("\n").split("\t")
                if len(p) < 11:
                    continue
                q, s, pid, qlen = p[0], p[1], float(p[2]), int(p[4])
                qs, qe = int(p[5]), int(p[6])
                qcov = 100.0 * (abs(qe - qs) + 1) / qlen
                hits.append((q, s, pid, qcov, float(p[10])))
        n_pass = sum(1 for h in hits if h[2] >= PASS_ID and h[3] >= PASS_COV)
        if not hits:
            rows.append([gid, "0", "", "", "", "", "0", "no hit below evalue 1e-5"])
            continue
        best = max(hits, key=lambda h: h[4])
        queries = len({h[0] for h in hits})
        best_pid = max(h[2] for h in hits)
        best_cov = max(h[3] for h in hits)
        rows.append([gid, str(queries), f"{best_pid:.1f}", f"{best_cov:.1f}", best[0], best[1], str(n_pass),
                     f"best bit score {best[4]:.0f}"])
    out = ROOT / "summary.tsv"
    with open(out, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["locustag", "n_queries_with_hit", "best_pident", "best_qcov", "best_query", "best_scaffold",
                    "n_hits_pass", "note"])
        w.writerows(rows)
    n_pass_genomes = sum(1 for r in rows if r[6] not in ("", "0", "NOT_RUN"))
    not_run = sum(1 for r in rows if r[1] == "NOT_RUN")
    print(f"genomes {len(genomes)}; not run {not_run}; genomes with a passing hit {n_pass_genomes}")


if __name__ == "__main__":
    main()
