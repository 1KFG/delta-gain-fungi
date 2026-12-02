#!/usr/bin/env python3
"""Compile the 15-cluster protein search (EBC 064): per genome and cluster table, with the BFD region holding the anchor
and its BiG-SCAPE family (gcf_panel67, cut-off 0.3), and a comparison of the protein-search carriers with the MIBiG-hit seeds
(v5 hits table, similarity 50 or more) for the five control clusters. No thresholds are tuned here."""
import csv, gzip, glob, hashlib, os, collections
W = os.path.dirname(os.path.abspath(__file__))
V5 = "/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/results/function/antismash"
G = "/bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi_wt_realdata/analysis/bgc_subset/gcf_panel67/results/regions_families.tsv.gz"
H = "/bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi/EBC_share/antismash_v5_20261127/mibig_hits_v5.tsv.gz"
PAN = "/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/pst_cluster_search_20261129/in/2026-11-28-ebc-claude-062-pst-cluster-protein-search.panel_genomes_and_pestalamide_B.csv.gz"
pan = {r["genome"]: r for r in csv.DictReader(gzip.open(PAN, "rt"))}
anch = {r["mibig"]: r for r in csv.DictReader(open(f"{W}/anchors.tsv"), delimiter="\t")}
fam = {(r["genome"], r["record"], int(r["region"])): r["family_c0.3"] for r in csv.DictReader(gzip.open(G, "rt"), delimiter="\t")}
def regions(g):
    p = f"{V5}/{hashlib.sha1(g.encode()).hexdigest()[:2]}/{g}.antismash.regions.tsv.gz"
    return list(csv.DictReader(gzip.open(p, "rt"), delimiter="\t"))
rcache = {}
out = []; carriers = {}
for b, a in anch.items():
    core = a["anchor"]; n = int(a["n_proteins"])
    for r in csv.DictReader(gzip.open(f"{W}/out_{b}/cluster_search_by_genome.tsv.gz", "rt"), delimiter="\t"):
        g = r["genome"]; sc = r[core + "_scaffold"]; st = r[core + "_start"]; rec = reg = fm = ""
        if sc and st:
            rcache.setdefault(g, regions(g))
            hit = [x for x in rcache[g] if x["record"] == sc and int(x["start"]) <= int(st) <= int(x["end"])]
            if hit: rec, reg = hit[0]["record"], hit[0]["region"]; fm = fam.get((g, rec, int(reg)), "")
        out.append(dict(mibig=b, compounds=a["compounds"], genome=g, strain_code=pan[g]["strain_code"], species=pan[g]["species"],
                        anchor=core, anchor_pident=r[core + "_pident"], anchor_qcov=r[core + "_qcov"], n_found=r["n_called"], n_queries=n,
                        longest_chain=r["longest_chain"], chain_has_anchor=r["chain_has_core"], chain_span_bp=r["chain_span_bp"], cls=r["class"],
                        anchor_record=rec, anchor_region=reg, family_c0_3=fm))
        if r["class"] == "cluster": carriers.setdefault(b, set()).add(g)
with gzip.open(f"{W}/validated_clusters_by_genome.tsv.gz", "wt", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(out[0]), delimiter="\t"); w.writeheader(); w.writerows(out)
# summary per cluster
sm = []
for b, a in anch.items():
    rows = [o for o in out if o["mibig"] == b]
    c = collections.Counter(o["cls"] for o in rows)
    sm.append([b, a["compounds"], a["anchor"], a["n_proteins"], a["min_genes_for_cluster_class"], c["cluster"], c["fragmented"], c["none_or_isolated"], max(float(o["anchor_pident"] or 0) for o in rows)])
with open(f"{W}/cluster_summary_by_cluster.tsv", "w") as fh:
    fh.write("mibig\tcompounds\tanchor\tn_proteins\tmin_genes\tn_cluster\tn_fragmented\tn_none_or_isolated\tmax_anchor_pident\n")
    for r in sm: fh.write("\t".join(map(str, r)) + "\n")
# controls: MIBiG-hit seeds
seeds = collections.defaultdict(set)
for r in csv.DictReader(gzip.open(H, "rt"), delimiter="\t"):
    if r["genome"] in pan and r["similarity"] and int(float(r["similarity"])) >= 50: seeds[r["mibig_accession"].split(".")[0]].add(r["genome"])
with open(f"{W}/controls_vs_mibig_seeds.tsv", "w") as fh:
    fh.write("mibig\tcompounds\tgenomes_with_mibig_hit_ge50\tgenomes_protein_cluster\toverlap\tonly_mibig\tonly_protein\n")
    for b, a in anch.items():
        s = seeds.get(b, set()); p = carriers.get(b, set())
        fh.write(f"{b}\t{a['compounds']}\t{len(s)}\t{len(p)}\t{len(s & p)}\t{len(s - p)}\t{len(p - s)}\n")
print(open(f"{W}/cluster_summary_by_cluster.tsv").read()); print(open(f"{W}/controls_vs_mibig_seeds.tsv").read())
