#!/usr/bin/env python3
"""Merge the chunk results of the anchor-only scan and summarise. Usage: reduce.py   (run in this folder)
Writes anchor_hits_all_genomes.tsv.gz, summary_by_identity.tsv, species_by_anchor.tsv.gz, top_species_per_anchor.tsv."""
import csv, glob, gzip, collections, os
W = os.path.dirname(os.path.abspath(__file__))
smp = {r["LOCUSTAG"]: r for r in csv.DictReader(open("/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD/samples.csv"))}
tot_by_sp = collections.Counter(r["SPECIES"] for r in smp.values())
rows = []
for f in sorted(glob.glob(f"{W}/out/best_hits_chunk_*.tsv.gz")):
    rows += list(csv.DictReader(gzip.open(f, "rt"), delimiter="\t"))
searched = len(glob.glob(f"{W}/chunks/chunk_*.txt"))
with gzip.open(f"{W}/anchor_hits_all_genomes.tsv.gz", "wt", newline="") as fh:
    w = csv.writer(fh, delimiter="\t")
    w.writerow(["genome", "anchor", "pident", "qcov", "evalue", "bitscore", "sseqid", "phylum", "class", "order", "family", "genus", "species", "strain"])
    for r in rows:
        s = smp.get(r["genome"], {})
        w.writerow([r["genome"], r["anchor"], r["pident"], r["qcov"], r["evalue"], r["bitscore"], r["sseqid"], s.get("PHYLUM", ""), s.get("CLASS", ""), s.get("ORDER", ""), s.get("FAMILY", ""), s.get("GENUS", ""), s.get("SPECIES", ""), s.get("STRAIN", "")])
TH = [30, 40, 50, 60, 70, 80, 90]
by = collections.defaultdict(list)
for r in rows: by[r["anchor"]].append(r)
with open(f"{W}/summary_by_identity.tsv", "w") as fh:
    fh.write("anchor\tgenomes_with_hit\t" + "\t".join(f"genomes_ge{t}" for t in TH) + "\tspecies_ge60\tgenera_ge60\tspecies_ge80\n")
    for a, rs in sorted(by.items()):
        p = [(float(r["pident"]), smp.get(r["genome"], {})) for r in rs]
        fh.write(a + "\t" + str(len(rs)) + "\t" + "\t".join(str(sum(1 for x, _ in p if x >= t)) for t in TH) +
                 f"\t{len({s.get('SPECIES') for x, s in p if x >= 60})}\t{len({s.get('GENUS') for x, s in p if x >= 60})}\t{len({s.get('SPECIES') for x, s in p if x >= 80})}\n")
sp = collections.defaultdict(lambda: [0, 0, 0, 0.0])
for a, rs in by.items():
    for r in rs:
        s = smp.get(r["genome"], {}).get("SPECIES", ""); p = float(r["pident"]); k = (s, a)
        sp[k][0] += p >= 40; sp[k][1] += p >= 60; sp[k][2] += p >= 80; sp[k][3] = max(sp[k][3], p)
with gzip.open(f"{W}/species_by_anchor.tsv.gz", "wt", newline="") as fh:
    w = csv.writer(fh, delimiter="\t"); w.writerow(["species", "anchor", "n_genomes_in_species", "n_ge40", "n_ge60", "n_ge80", "max_pident"])
    for (s, a), v in sorted(sp.items()): w.writerow([s, a, tot_by_sp.get(s, 0), v[0], v[1], v[2], v[3]])
with open(f"{W}/top_species_per_anchor.tsv", "w") as fh:
    fh.write("anchor\trank\tspecies\tn_genomes_in_species\tn_ge80\tmax_pident\n")
    for a in sorted(by):
        c = sorted(((v[2], v[3], s) for (s, aa), v in sp.items() if aa == a), reverse=True)[:12]
        for i, (n80, mx, s) in enumerate(c, 1): fh.write(f"{a}\t{i}\t{s}\t{tot_by_sp.get(s, 0)}\t{n80}\t{mx}\n")
print(len(rows), "best-hit rows;", len({r['genome'] for r in rows}), "genomes with a hit;", searched, "chunks")
print(open(f"{W}/summary_by_identity.tsv").read())
