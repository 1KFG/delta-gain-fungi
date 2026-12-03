import gzip, csv, collections, sys
D = "/bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi/EBC_share/antismash_v5_20261127/"
def rows(f):
    with gzip.open(D+f, "rt") as h:
        for r in csv.DictReader(h, delimiter="\t"):
            yield r
phy = {r["genome"]: (r["phylum"], r["class"], r["transl_table"]) for r in rows("genomes_v5.tsv.gz")}
n_reg = 0; n_terp = 0; pure = 0; prec_only = 0; terp_genomes = set()
by_phy_reg = collections.Counter(); by_phy_terp = collections.Counter()
per_genome = collections.Counter(); edge_terp = 0
cls_terp = collections.Counter(); cls_known = collections.Counter()
terp_key = {}
multi_terp = 0; cats = collections.Counter()
for r in rows("regions_v5.tsv.gz"):
    n_reg += 1
    g = r["genome"]; p = phy.get(g, ("NA",))[0]
    by_phy_reg[p] += 1
    prods = [x.strip() for x in r["products"].split(";")]
    if "terpene" in prods:
        n_terp += 1; by_phy_terp[p] += 1; terp_genomes.add(g); per_genome[g] += 1
        if r["contig_edge"] == "true": edge_terp += 1
        if prods == ["terpene"]: pure += 1
        if sum(1 for x in prods if x.startswith("terpene")) > 1: multi_terp += 1
        cls_terp[r["status"]] += 1
        for c in r["categories"].split(";"): cats[c] += 1
        terp_key[(g, r["record"], r["region"])] = r
print("regions_total", n_reg)
print("terpene_regions (product list contains 'terpene')", n_terp, f"{100*n_terp/n_reg:.2f}%")
print("  product exactly 'terpene'", pure)
print("  contig_edge true", edge_terp, f"{100*edge_terp/n_terp:.1f}%")
print("genomes with >=1 terpene", len(terp_genomes))
import statistics
vals = sorted(per_genome.values())
print("terpene regions per terpene-genome: median", statistics.median(vals), "max", vals[-1], "mean %.2f" % statistics.mean(vals))
print("status of terpene regions", dict(cls_terp))
print("categories", dict(cats))
print("--- by phylum: regions, terpene regions, pct, genomes_with_terpene(per-genome sample only)")
for p, n in by_phy_reg.most_common():
    t = by_phy_terp[p]
    print(f"{p}\t{n}\t{t}\t{100*t/n:.1f}%")
# MIBiG class among terpene regions
mh = collections.Counter(); mh_known = 0; compounds = collections.Counter(); mh_rows = 0
for r in rows("mibig_hits_v5.tsv.gz"):
    key = (r["genome"], r["record"], r["region"])
    if key in terp_key:
        mh_rows += 1
        if r["mibig_class"] and "terpene" in r["mibig_class"].lower():
            mh["terpene"] += 1
            compounds[(r["mibig_accession"], r["mibig_compounds"])] += 1
        else:
            mh["other:" + r["mibig_class"]] += 1
print("MIBiG hit rows on terpene regions", mh_rows)
print("class of those hits", mh.most_common(12))
print("distinct terpene MIBiG entries hit:", len(compounds))
print("top terpene MIBiG entries:", compounds.most_common(15))
