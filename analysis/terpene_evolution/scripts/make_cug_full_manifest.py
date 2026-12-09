#!/usr/bin/env python3
"""Build the manifest for the full code-12 run: every table-12 genome with an exact-token
terpene region in v5, minus the 10 pilot genomes. Packs genomes into bundles of about
1 hour each, balanced by contig count (wall time follows contig count; PLAN.md §8c point 4).

Output (cug_full/manifest.tsv): bundle, genome (BFD short ID), folder (BFD genome folder name),
n_contigs, n_v5_terpene_regions. Also writes cug_full/bundles.tsv (bundle, n_genomes, sum_contigs).

Standard library only. Reads the v5 export (gzipped) and the BFD seqdb.
"""
import gzip
import os
import sys
from collections import defaultdict

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))  # analysis/terpene_evolution
V5 = "/bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi/EBC_share/antismash_v5_20261127"
RUNS = "/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs"
SEQDB = os.path.join(RUNS, "seqdb", "genomes.tsv")
PER_BUNDLE = 15  # genomes per SLURM task (about 1 h at a mean of 244 s per genome)


def rows(path):
    with gzip.open(path, "rt") as fh:
        header = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            yield dict(zip(header, line.rstrip("\n").split("\t")))


def main():
    t12 = {r["genome"] for r in rows(os.path.join(V5, "genomes_v5.tsv.gz")) if r["transl_table"] == "12"}

    n_terp = defaultdict(int)
    for r in rows(os.path.join(V5, "regions_v5.tsv.gz")):
        if "terpene" in r["products"].split(";"):
            n_terp[r["genome"]] += 1

    pilot = {line.split("\t")[0] for line in open(os.path.join(ROOT, "pilot_genomes.tsv")) if line.strip()}

    folder = {}
    with open(SEQDB) as fh:
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) >= 3 and parts[0] in t12:
                folder[parts[0]] = os.path.basename(os.path.dirname(os.path.dirname(parts[2])))

    targets = sorted(g for g in t12 if n_terp.get(g, 0) > 0 and g not in pilot)
    missing = [g for g in targets if g not in folder]
    if missing:
        print(f"no seqdb folder for {len(missing)} genomes: {missing[:5]}", file=sys.stderr)

    contigs = {}
    for g in targets:
        if g not in folder:
            continue
        fa = os.path.join(RUNS, "genome_annotation", folder[g], "predict_results", folder[g] + ".scaffolds.fa.gz")
        n = 0
        with gzip.open(fa, "rt") as fh:
            for line in fh:
                if line.startswith(">"):
                    n += 1
        contigs[g] = n

    done = [g for g in targets if g in contigs]
    # balance: largest contig counts first, each to the currently lightest bundle
    n_bundles = max(1, -(-len(done) // PER_BUNDLE))
    loads = [0] * n_bundles
    members = [[] for _ in range(n_bundles)]
    for g in sorted(done, key=lambda x: -contigs[x]):
        b = min(range(n_bundles), key=lambda i: (loads[i] if len(members[i]) < PER_BUNDLE else 10**12))
        members[b].append(g)
        loads[b] += contigs[g]

    outdir = os.path.join(ROOT, "cug_full")
    os.makedirs(outdir, exist_ok=True)
    with open(os.path.join(outdir, "manifest.tsv"), "w") as fh:
        fh.write("bundle\tgenome\tfolder\tn_contigs\tn_v5_terpene_regions\n")
        for b, mem in enumerate(members):
            for g in mem:
                fh.write(f"{b}\t{g}\t{folder[g]}\t{contigs[g]}\t{n_terp[g]}\n")
    with open(os.path.join(outdir, "bundles.tsv"), "w") as fh:
        fh.write("bundle\tn_genomes\tsum_contigs\n")
        for b, mem in enumerate(members):
            fh.write(f"{b}\t{len(mem)}\t{loads[b]}\n")
    print(f"targets {len(targets)}; with folder and contig count {len(done)}; bundles {n_bundles}")


if __name__ == "__main__":
    main()
