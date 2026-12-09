#!/usr/bin/env python3.12
"""Build one profile HMM per labelled MCO family and validate by leave-one-out. Run from analysis/pathway_census with mafft and hmmer on PATH.
Output dir $MCO_OUT (default results/mco_family_classifier): <family>.aln.faa, <family>.hmm, loo_scores.tsv (every labelled sequence scored against the 8 HMMs; the HMM of its own family built without it; the family alignment is not re-made, the held-out row is removed from it).
Writes tables/loo_confusion.tsv and prints accuracy."""
import os, subprocess, glob, collections, pandas as pd
from Bio import SeqIO
OUT = os.environ.get("MCO_OUT", "results/mco_family_classifier"); os.makedirs(OUT, exist_ok=True)
fams = sorted(os.path.basename(f)[:-4] for f in glob.glob("candidate_search/mco_family_classifier/labelled/*.faa"))
def run(c, **k): return subprocess.run(c, check=True, capture_output=True, text=True, **k)
seqs = {}
for f in fams:
    a = f"{OUT}/{f}.aln.faa"
    if not os.path.exists(a):
        p = run(["mafft", "--thread", "4", "--maxiterate", "1000", "--localpair", f"candidate_search/mco_family_classifier/labelled/{f}.faa"]); open(a, "w").write(p.stdout)
    run(["hmmbuild", "--amino", "-n", f, f"{OUT}/{f}.hmm", a])
    seqs[f] = {r.id.split("|")[0]: r for r in SeqIO.parse(a, "fasta")}
allfa = f"{OUT}/labelled_all.faa"
with open(allfa, "w") as o:
    for f in fams:
        for r in SeqIO.parse(f"candidate_search/mco_family_classifier/labelled/{f}.faa", "fasta"): o.write(f">{r.id.split('|')[0]}\n{r.seq}\n")
def search(hmm, fa):
    p = run(["hmmsearch", "--noali", "--cpu", "4", "-Z", "1000", "--tblout", "/dev/stdout", "-o", "/dev/null", hmm, fa]); r = {}
    for l in p.stdout.splitlines():
        if not l.startswith("#"): x = l.split(); r[x[0]] = float(x[5])
    return r
full = {f: search(f"{OUT}/{f}.hmm", allfa) for f in fams}
rows = []
for f in fams:
    for acc in seqs[f]:
        sc = {g: full[g].get(acc, 0.0) for g in fams}
        # own-family HMM built without this sequence
        keep = [r for k, r in seqs[f].items() if k != acc]
        tmp = f"{OUT}/_loo.aln"; SeqIO.write(keep, tmp, "fasta"); run(["hmmbuild", "--amino", "-n", f, f"{OUT}/_loo.hmm", tmp])
        q = f"{OUT}/_q.faa"; SeqIO.write([r for r in SeqIO.parse(allfa, "fasta") if r.id == acc], q, "fasta")
        sc[f] = search(f"{OUT}/_loo.hmm", q).get(acc, 0.0)
        best = max(sc, key=sc.get); second = sorted(sc.values())[-2]
        rows.append(dict(acc=acc, family=f, call=best, best=sc[best], second=second, margin=sc[best] - second, **{"s_" + g: v for g, v in sc.items()}))
d = pd.DataFrame(rows); d.to_csv(f"{OUT}/loo_scores.tsv", sep="\t", index=False)
cm = pd.crosstab(d.family, d.call); cm.to_csv("candidate_search/mco_family_classifier/tables/loo_confusion.tsv", sep="\t")
print(cm.to_string()); print("LOO accuracy:", round((d.family == d.call).mean(), 3), "n =", len(d))
print(d.assign(ok=d.family == d.call).groupby("family").agg(n=("acc", "size"), correct=("ok", "sum"), median_margin=("margin", "median")).to_string())
