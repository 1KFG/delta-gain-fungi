#!/usr/bin/env python3
"""Compile the BFD-wide chain test for griseofulvin (BGC0000070), notoamide (BGC0000818) and mycophenolic acid (BGC0001677) in genomes whose
anchor is at 60% or more. Writes chain_by_genome.tsv.gz (genome, taxonomy, anchor identity, proteins found, chain, class, anchor region) and
chain_by_species.tsv (per cluster and species: genomes tested, class counts, genomes at 80% anchor identity). No thresholds are tuned here."""
import csv, gzip, hashlib, os, collections
W = os.path.dirname(os.path.abspath(__file__))
V5 = "/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/results/function/antismash"
A = {"BGC0000070": ("ADI24953.1", "griseofulvin/alternariol", 21), "BGC0000818": ("AGC83576.1", "notoamide", 18), "BGC0001677": ("API82664.1", "mycophenolic acid", 7)}
smp = {r["LOCUSTAG"]: r for r in csv.DictReader(open("/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD/samples.csv"))}
def regions(g):
    p = f"{V5}/{hashlib.sha1(g.encode()).hexdigest()[:2]}/{g}.antismash.regions.tsv.gz"
    return list(csv.DictReader(gzip.open(p, "rt"), delimiter="\t")) if os.path.exists(p) else []
out = []
for b, (core, comp, n) in A.items():
    for r in csv.DictReader(gzip.open(f"{W}/out_{b}/cluster_search_by_genome.tsv.gz", "rt"), delimiter="\t"):
        g = r["genome"]; s = smp.get(g, {}); sc = r[core + "_scaffold"]; st = r[core + "_start"]; rec = reg = prod = ""
        if sc and st:
            hit = [x for x in regions(g) if x["record"] == sc and int(x["start"]) <= int(st) <= int(x["end"])]
            if hit: rec, reg, prod = hit[0]["record"], hit[0]["region"], hit[0]["products"]
        out.append(dict(mibig=b, compounds=comp, genome=g, genus=s.get("GENUS", ""), species=r["species"], strain=r["strain"], anchor=core,
                        anchor_pident=r[core + "_pident"], anchor_qcov=r[core + "_qcov"], n_found=r["n_called"], n_queries=n, longest_chain=r["longest_chain"],
                        chain_has_anchor=r["chain_has_core"], chain_span_bp=r["chain_span_bp"], cls=r["class"], anchor_record=rec, anchor_region=reg, region_products=prod))
with gzip.open(f"{W}/chain_by_genome.tsv.gz", "wt", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(out[0]), delimiter="\t"); w.writeheader(); w.writerows(out)
sp = collections.defaultdict(lambda: collections.Counter())
for o in out:
    k = (o["mibig"], o["compounds"], o["species"]); c = sp[k]; c["genomes"] += 1; c[o["cls"]] += 1
    if float(o["anchor_pident"] or 0) >= 80: c["anchor_ge80"] += 1
    c["max_pident"] = max(c["max_pident"], float(o["anchor_pident"] or 0))
with open(f"{W}/chain_by_species.tsv", "w") as fh:
    fh.write("mibig\tcompounds\tspecies\tgenomes_tested\tcluster\tfragmented\tnone_or_isolated\tanchor_ge80\tmax_anchor_pident\n")
    for (b, comp, s), c in sorted(sp.items(), key=lambda kv: (kv[0][0], -kv[1]["cluster"], -kv[1]["fragmented"], kv[0][2])):
        fh.write(f"{b}\t{comp}\t{s}\t{c['genomes']}\t{c['cluster']}\t{c['fragmented']}\t{c['none_or_isolated']}\t{c['anchor_ge80']}\t{c['max_pident']}\n")
for b in A:
    rows = [o for o in out if o["mibig"] == b]; c = collections.Counter(o["cls"] for o in rows)
    nsp = len({o["species"] for o in rows if o["cls"] == "cluster"})
    print(b, A[b][1], "genomes", len(rows), dict(c), "species with a cluster-class genome:", nsp)
