#!/usr/bin/env python3
"""Summarise diamond hits per family and genome; call ATPG/DDGS/OMT neighbourhoods.
Hit filter (PROPOSED): evalue <= 1e-20, query coverage >= 0.5, subject coverage >= 0.5.
Gene order comes from the 1KFG GFF3 files. Usage: summarise.py RESULTDIR"""
import sys, csv, collections, pathlib, glob, os
R = pathlib.Path(sys.argv[1])
SAMPLES = "/bigdata/stajichlab/shared/projects/Mycosporine/samples.csv"
GFFDIR = "/bigdata/stajichlab/shared/projects/1KFG/common_annotate/distribute/gff"
EMAX, COV = 1e-20, 0.5
FAMS = ("DDGS", "OMT", "ATPG")

samples = {r["LOCUSTAG"]: r for r in csv.DictReader(open(SAMPLES))}
hits = collections.defaultdict(dict)       # (fam, origin) -> {target: bitscore}
with open(R / "diamond_hits.tsv") as fh:
    for line in fh:
        q, s, pid, aln, qlen, slen, qs, qe, ss, se, ev, bit = line.rstrip("\n").split("\t")
        fam, origin, _ = q.split("|")
        qcov = (int(qe) - int(qs) + 1) / int(qlen); scov = (abs(int(se) - int(ss)) + 1) / int(slen)
        if float(ev) <= EMAX and qcov >= COV and scov >= COV:
            d = hits[(fam, origin)]; d[s] = max(d.get(s, 0), float(bit))

def genome(t): return t.split("_")[0]
rows = []
perfam = collections.defaultdict(lambda: collections.defaultdict(set))   # fam -> genome -> targets
for (fam, origin), d in sorted(hits.items()):
    g = {genome(t) for t in d}
    rows.append((fam, origin, len(d), len(g)))
    for t in d: perfam[fam][genome(t)].add(t)
with open(R / "hits_per_query.tsv", "w") as fh:
    fh.write("family\tquery_origin\tproteins\tgenomes\n")
    for r in rows: fh.write("\t".join(map(str, r)) + "\n")

# overlap of Phaffia-query and older-query hit sets
with open(R / "query_overlap.tsv", "w") as fh:
    fh.write("family\tphaffia_only\tolder_only\tboth\n")
    for fam in FAMS:
        a, b = set(hits[(fam, "phaffia")]), set(hits[(fam, "older")])
        fh.write(f"{fam}\t{len(a-b)}\t{len(b-a)}\t{len(a&b)}\n")

# gene order per genome, only for genomes that have >=2 families
allg = {g for fam in FAMS for g in perfam[fam]}
multi = [g for g in allg if sum(g in perfam[f] for f in FAMS) >= 2]
gff_by_tag = {}
for p in glob.glob(GFFDIR + "/*.gff3"):
    with open(p) as fh:
        for line in fh:
            if line.startswith("#"): continue
            f = line.split("\t")
            if len(f) > 8 and f[2] == "gene":
                gff_by_tag[f[8].split("ID=")[1].split(";")[0].split("_")[0]] = p; break
def order(path):
    genes = []
    for line in open(path):
        if line.startswith("#"): continue
        f = line.rstrip("\n").split("\t")
        if len(f) > 8 and f[2] == "gene":
            genes.append((f[0], int(f[3]), f[8].split("ID=")[1].split(";")[0]))
    genes.sort(); return {gid: i for i, (_, _, gid) in enumerate(genes)}, {gid: c for c, _, gid in genes}
def gid(t): return t.rsplit("-T", 1)[0]
out = open(R / "genome_calls.tsv", "w")
out.write("locustag\tspecies\tphylum\tclass\tDDGS\tOMT\tATPG\tmin_gene_distance_ATPG_DDGS\tmin_gene_distance_DDGS_OMT\tmin_gene_distance_ATPG_OMT\tphaffia_ddgs_hit\tphaffia_atpg_hit\n")
phaf = {f: {genome(t) for t in hits[(f, "phaffia")]} for f in FAMS}
for g in sorted(multi):
    path = gff_by_tag.get(g)
    idx = chrom = None
    if path: idx, chrom = order(path)
    def dist(a, b):
        if idx is None: return "NA"
        best = None
        for x in perfam[a].get(g, ()):
            for y in perfam[b].get(g, ()):
                ix, iy = idx.get(gid(x)), idx.get(gid(y))
                if ix is None or iy is None or chrom[gid(x)] != chrom[gid(y)]: continue
                d = abs(ix - iy); best = d if best is None or d < best else best
        return "NA" if best is None else best
    s = samples.get(g, {})
    out.write("\t".join(map(str, [g, s.get("SPECIES", ""), s.get("PHYLUM", ""), s.get("CLASS", ""),
        len(perfam["DDGS"].get(g, ())), len(perfam["OMT"].get(g, ())), len(perfam["ATPG"].get(g, ())),
        dist("ATPG", "DDGS"), dist("DDGS", "OMT"), dist("ATPG", "OMT"), g in phaf["DDGS"], g in phaf["ATPG"]])) + "\n")
out.close()
print("done", len(multi), "genomes with >=2 families")
