#!/usr/bin/env python3
"""Compare antiSMASH lite runs WITH --cb-general (cbg_check/with_cbg) against the v5 per-genome store (no --cb-general).
Region key = (record, region). Compared: regions (start, end, products, contig_edge, n_cds, n_biosynthetic); known (rank, accession,
similarity, core_gene_hits, gene_hits); known_pairs (set of rows). Writes compare_summary.tsv and compare_diffs.tsv."""
import csv, gzip, hashlib, os, sys
V5 = "/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/results/function/antismash"
HERE = os.path.dirname(os.path.abspath(__file__))
def rd(p):
    with gzip.open(p, "rt") as fh: return list(csv.DictReader(fh, delimiter="\t"))
def v5(g, kind):
    b = hashlib.sha1(g.encode()).hexdigest()[:2]; return f"{V5}/{b}/{g}.antismash.{kind}.tsv.gz"
sel = list(csv.DictReader(open(f"{HERE}/selection.tsv"), delimiter="\t"))
summ, diffs = [], []
for s in sel:
    g = s["locustag"]; w = f"{HERE}/with_cbg/{g}.regions.tsv.gz"
    if not os.path.exists(w): continue
    def cmp(kind, keyf, valf):
        a = {keyf(r): valf(r) for r in rd(f"{HERE}/with_cbg/{g}.{kind}.tsv.gz")}
        b = {keyf(r): valf(r) for r in rd(v5(g, kind))}
        only_a, only_b = set(a) - set(b), set(b) - set(a)
        chg = [k for k in a if k in b and a[k] != b[k]]
        for k in only_a: diffs.append((g, kind, "only_with_cbg", k, a[k], ""))
        for k in only_b: diffs.append((g, kind, "only_v5", k, "", b[k]))
        for k in chg: diffs.append((g, kind, "changed", k, a[k], b[k]))
        return len(a), len(b), len(only_a), len(only_b), len(chg)
    r = cmp("regions", lambda r: (r["record"], r["region"]), lambda r: (r["start"], r["end"], r["products"], r["contig_edge"], r["n_cds"], r["n_biosynthetic"]))
    k = cmp("known", lambda r: (r["record"], r["region"], r["rank"]), lambda r: (r["mibig_accession"], r["similarity"], r["core_gene_hits"], r["gene_hits"]))
    p = cmp("known_pairs", lambda r: (r["record"], r["region"], r["rank"], r["query_locus_tag"], r["mibig_gene"]), lambda r: (r["perc_ident"], r["perc_coverage"]))
    summ.append([s["class"], g, s["species"], *r, *k, *p])
cols = ["class", "genome", "species"] + [f"{t}_{x}" for t in ("regions", "known", "pairs") for x in ("with", "v5", "only_with", "only_v5", "changed")]
with open(f"{HERE}/compare_summary.tsv", "w") as fh:
    w = csv.writer(fh, delimiter="\t"); w.writerow(cols); w.writerows(summ)
with open(f"{HERE}/compare_diffs.tsv", "w") as fh:
    w = csv.writer(fh, delimiter="\t"); w.writerow(["genome", "table", "kind", "key", "with_cbg", "v5"]); w.writerows(diffs)
n = len(summ); bad = sum(1 for r in summ if any(r[i] for i in (5, 6, 7, 10, 11, 12, 15, 16, 17)))
print(n, "genomes compared;", bad, "with any difference;", len(diffs), "difference rows")
