#!/usr/bin/env python3.12
"""Floor check for sod_cuzn (owner decision 2026-11-27: decoy check only; the rule table is not changed).
Reads the floor-100 search of the sod_cuzn HMM (results/step5/ros_metal/sod_floor_check/search) and the genome table.
Writes extra_rows.tsv.zst-ready candidate rows between 100 and the rule floor, and a table of extra hits and genomes per phylum for a set of floors."""
import csv, glob, io, subprocess, sys, collections
RULE = 242.7
d = "results/step5/ros_metal/sod_floor_check"
gt = subprocess.run(["zstd", "-dc", "results/manifests/genomes.corrected.tsv.zst"], capture_output=True, check=True).stdout.decode()
ph, tot = {}, collections.Counter()
for r in csv.DictReader(io.StringIO(gt), delimiter="\t"):
    if r["has_proteins"] != "True": continue
    ph[r["locustag"]] = r["phylum"]; tot[r["phylum"]] += 1
    if r["alias_prefix"]: ph[r["alias_prefix"]] = r["phylum"]
for r in csv.DictReader(open("prefix_aliases.tsv"), delimiter="\t"):
    ph[r["alias_prefix"]] = ph.get(r["locustag"], "?")
rows = []
hdr = None
for p in sorted(glob.glob(d + "/search/candidates.chunk*.zst")):
    for l in subprocess.run(["zstd", "-dc", p], capture_output=True, check=True).stdout.decode().splitlines():
        if l.startswith("#"): continue
        f = l.split("\t")
        if f[0] == "protein_id":
            hdr = hdr or f; continue
        rows.append(f)
print(len(rows), "rows >= 100")
sc = [(r[0], float(r[2]), l) for r, l in [(r, r) for r in rows]]
base = {p for p, s, _ in sc if s >= RULE}
basegen = collections.defaultdict(set)
for p, s, _ in sc:
    if s >= RULE: basegen[ph.get(p.split("_")[0], "?")].add(p.split("_")[0])
focus = ["Basidiomycota", "Mucoromycota", "Chytridiomycota", "Ascomycota"]
out = open(d + "/floor_table.tsv", "w")
out.write("floor\tphylum\tgenomes_in_phylum\tgenomes_with_hit_at_rule_floor\textra_rows\tgenomes_with_extra_rows\tgenomes_gaining_a_first_hit\n")
for fl in (200, 175, 150, 145, 140, 125, 100):
    for phy in focus:
        ex = [(p, s) for p, s, _ in sc if fl <= s < RULE and ph.get(p.split("_")[0], "?") == phy]
        eg = {p.split("_")[0] for p, s in ex}
        out.write(f"{fl}\t{phy}\t{tot[phy]}\t{len(basegen[phy])}\t{len(ex)}\t{len(eg)}\t{len(eg - basegen[phy])}\n")
out.close()
print(open(d + "/floor_table.tsv").read())
# extra rows (100 <= score < rule) as candidate rows for placement
with open(d + "/extra_rows.tsv", "w") as fo:
    fo.write("\t".join(hdr[:-1] + ["step_id"]) + "\n")
    for r in rows:
        if float(r[2]) < RULE:
            fo.write("\t".join(r[:-1] + ["sodfloor"]) + "\n")
hist = collections.Counter(int(float(r[2]) // 25 * 25) for r in rows)
print(sorted(hist.items()))
