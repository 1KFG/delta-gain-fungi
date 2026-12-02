#!/usr/bin/env python3
"""Turn the BiG-SCAPE 2.0.3 output of the 67 panel genomes into the tables of ebc-claude-063.
Usage: build_gcf_tables.py BIGSCAPE_OUTPUT_FILES_DIR PANEL_CSV OUTDIR
Writes: regions_families.tsv.gz (genome, record, region, class, category, one family column per cutoff),
        families_c<cutoff>.tsv.gz (family_id, class, n_regions, n_genomes, n_genera, genera),
        cutoffs_summary.tsv (families, singletons and largest family per cutoff and class)."""
import csv, glob, gzip, os, re, sys, collections
root, panelcsv, out = sys.argv[1:4]
os.makedirs(out, exist_ok=True)
panel = {r["genome"]: r for r in csv.DictReader(gzip.open(panelcsv, "rt"))}
cuts = sorted({re.search(r"_c([0-9.]+)$", d).group(1) for d in glob.glob(f"{root}/*_c*") if os.path.isdir(d)}, key=float)
ann = {}
d0 = glob.glob(f"{root}/*_c{cuts[0]}")[0]
for r in csv.DictReader(open(f"{d0}/record_annotations.tsv"), delimiter="\t"):
    ann[r["Record"]] = r
def key(rec):  # 'F6697383__JAPDFC010000043.1.region001.gbk_region_1' -> genome, record, region
    m = re.match(r"([^_]+)__(.+)\.region(\d+)\.gbk", rec)
    return m.group(1), m.group(2), int(m.group(3))
fam = {c: {} for c in cuts}; stats = []
for c in cuts:
    d = glob.glob(f"{root}/*_c{c}")[0]
    for f in glob.glob(f"{d}/*/*_clustering_c{c}.tsv"):
        cls = os.path.basename(os.path.dirname(f))
        for r in csv.DictReader(open(f), delimiter="\t"):
            fam[c][r["Record"]] = (cls, f"c{c}_{r['Family']}")
    missing = len(ann) - len(fam[c]); 
    by = collections.defaultdict(list)
    for rec, (cls, fid) in fam[c].items(): by[(cls, fid)].append(rec)
    cs = collections.defaultdict(lambda: [0, 0, 0])
    rows = []
    for (cls, fid), recs in by.items():
        gens = {key(r)[0] for r in recs}; genera = sorted({panel[g]["species"].split()[0] for g in gens if g in panel})
        rows.append([fid, cls, len(recs), len(gens), len(genera), ";".join(genera)])
        s = cs[cls]; s[0] += 1; s[1] += (len(recs) == 1); s[2] = max(s[2], len(recs))
    with gzip.open(f"{out}/families_c{c}.tsv.gz", "wt") as fh:
        w = csv.writer(fh, delimiter="\t"); w.writerow(["family_id", "class", "n_regions", "n_genomes", "n_genera", "genera"])
        for r in sorted(rows, key=lambda r: -r[2]): w.writerow(r)
    for cls, s in sorted(cs.items()): stats.append([c, cls, s[0], s[1], s[2], missing])
with open(f"{out}/cutoffs_summary.tsv", "w") as fh:
    w = csv.writer(fh, delimiter="\t"); w.writerow(["cutoff", "class", "families", "singleton_families", "largest_family_regions", "records_without_family"]); w.writerows(stats)
with gzip.open(f"{out}/regions_families.tsv.gz", "wt") as fh:
    w = csv.writer(fh, delimiter="\t"); w.writerow(["genome", "record", "region", "class", "category"] + [f"family_c{c}" for c in cuts])
    for rec, a in sorted(ann.items(), key=lambda kv: key(kv[0])):
        g, rc, rg = key(rec)
        w.writerow([g, rc, rg, a["Class"], a["Category"]] + [fam[c].get(rec, ("", ""))[1] for c in cuts])
print(len(ann), "regions;", "cutoffs", cuts)
for r in stats: print(r)
