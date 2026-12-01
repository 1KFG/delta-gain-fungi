#!/usr/bin/env python3.12
"""Sampling check of a joint tree: clusters and drawn representatives per best step, and candidates covered.
Usage: sampling_check.py <run folder> <scores tsv> <out tsv>. Reads clusters.tsv.zst, rep_ids.txt, the scores table (best_step)."""
import csv, subprocess, sys, collections
run, scores, out = sys.argv[1:4]
best = {r["protein_id"]: r["best_step"] for r in csv.DictReader(open(scores), delimiter="\t")}
txt = subprocess.run(["zstd", "-dc", f"{run}/clusters.tsv.zst"], capture_output=True, check=True).stdout.decode().splitlines()
clu = collections.defaultdict(list)
for l in txt:
    a, b = l.split("\t")[:2]
    clu[a].append(b)
reps = {l.strip() for l in open(f"{run}/rep_ids.txt") if l.strip()}
tab = collections.defaultdict(lambda: collections.Counter())
for rep, mem in clu.items():
    st = best[rep]
    tab[st]["clusters"] += 1
    tab[st]["domains_in_clusters"] += len(mem)
    if rep in reps:
        tab[st]["reps_in_tree"] += 1
        tab[st]["domains_in_clusters_of_reps"] += len(mem)
    mixed = len({best[m] for m in mem}) > 1
    tab[st]["mixed_step_clusters"] += int(mixed)
cols = ["clusters", "reps_in_tree", "domains_in_clusters", "domains_in_clusters_of_reps", "mixed_step_clusters"]
with open(out, "w") as fo:
    fo.write("best_step_of_representative\t" + "\t".join(cols) + "\n")
    for st in sorted(tab):
        fo.write(st + "\t" + "\t".join(str(tab[st][c]) for c in cols) + "\n")
print(open(out).read())
