#!/usr/bin/env python3.12
"""SOD tree with representatives of the extra hits (rows scoring 140 to 242.7 of Basidiomycota, Mucoromycota, Chytridiomycota). Tables on stdout."""
import csv, io, subprocess, collections, statistics
R = "results/step5/ros_metal"; O = f"{R}/sod2_joint"
gt = subprocess.run(["zstd", "-dc", "results/manifests/genomes.corrected.tsv.zst"], capture_output=True, check=True).stdout.decode()
ph, gen = {}, collections.defaultdict(set)
for r in csv.DictReader(io.StringIO(gt), delimiter="\t"):
    if r["has_proteins"] != "True": continue
    ph[r["locustag"]] = r["phylum"]; gen[r["phylum"]].add(r["locustag"])
    if r["alias_prefix"]: ph[r["alias_prefix"]] = r["phylum"]
for r in csv.DictReader(open("prefix_aliases.tsv"), delimiter="\t"): ph[r["alias_prefix"]] = ph.get(r["locustag"], "?")
ex = {l.strip() for l in open(f"{R}/sod_floor_check/extra_ids_140.txt") if l.strip()}
P = lambda p: ph.get(p.split("_")[0], "?")
A = {r["query"]: r["our_clade"] for r in csv.DictReader(open(f"{O}/assign.sod_cuzn.tsv"), delimiter="\t")}
pend = {r["protein_id"]: float(r["pendant_length"]) for r in csv.DictReader(open(f"{O}/placements_detail.sod_cuzn.tsv"), delimiter="\t")}
cuzn_rows = {r["protein_id"] for r in csv.DictReader(open("results/search/sod2_joint/sod2_scores.tsv"), delimiter="\t") if r["score_sod_cuzn"]}
orig = cuzn_rows - ex
focus = ["Basidiomycota", "Mucoromycota", "Chytridiomycota"]
print("TABLE 1: extra hits in the sod_cuzn target (phylum; genomes of phylum; extra rows; placed; in target; share; genomes with extra row; genomes with extra row in target)")
for phy in focus:
    ps = [p for p in ex if P(p) == phy]; pl = [p for p in ps if p in A]; tg = [p for p in pl if A[p] == "target"]
    print(phy, len(gen[phy]), len(ps), len(pl), len(tg), f"{len(tg)/len(ps):.3f}", len({p.split('_')[0] for p in ps}), len({p.split('_')[0] for p in tg}), sep="\t")
ps = list(ex); tg = [p for p in ps if A.get(p) == "target"]
print("ALL 3 phyla", sum(len(gen[x]) for x in focus), len(ps), len([p for p in ps if p in A]), len(tg), f"{len(tg)/len(ps):.3f}", sep="\t")
tgo = [p for p in orig if A.get(p) == "target"]
print("original rows (>=242.7, all phyla)", len(orig), "placed", len([p for p in orig if p in A]), "in target", len(tgo), f"{len(tgo)/len(orig):.3f}")
print("\nTABLE 2: pendant length (n; median; p95; share >1.0)")
def st(v):
    v = sorted(v); return len(v), round(statistics.median(v), 3), round(v[int(.95 * len(v))], 3), f"{sum(x > 1 for x in v)/len(v):.3f}"
for phy in focus: print("extra", phy, *st([pend[p] for p in ex if P(p) == phy and p in pend]), sep="\t")
print("extra ALL", *st([pend[p] for p in ex if p in pend]), sep="\t")
print("original ALL", *st([pend[p] for p in orig if p in pend]), sep="\t")
print("original Basidiomycota", *st([pend[p] for p in orig if P(p) == "Basidiomycota" and p in pend]), sep="\t")
print("\nTABLE 3: sampling of the extra hits (phylum; extra rows; clusters whose representative is an extra-group protein; drawn leaves; extra rows in a cluster with a leaf; share)")
txt = subprocess.run(["zstd", "-dc", f"{O}/clusters.tsv.zst"], capture_output=True, check=True).stdout.decode().splitlines()
reps = {l.strip() for l in open(f"{O}/rep_ids.txt") if l.strip()}
cl = collections.defaultdict(list)
for l in txt:
    a, b = l.split("\t")[:2]; cl[a].append(b)
for phy in focus:
    exp = [p for p in ex if P(p) == phy]
    inleaf = 0; ncl = 0; ndraw = 0
    expset = set(exp)
    for rep, mem in cl.items():
        m = [x for x in mem if x in expset]
        if not m: continue
        ncl += 1; ndraw += rep in reps
        if rep in reps: inleaf += len(m)
    print(phy, len(exp), ncl, ndraw, inleaf, f"{inleaf/len(exp):.3f}", sep="\t")
tot = sum(1 for p in ex if any(True for _ in []) ) 
allin = sum(len([x for x in mem if x in ex]) for rep, mem in cl.items() if rep in reps)
print("ALL", len(ex), "in a cluster with a leaf:", allin, f"{allin/len(ex):.3f}")
