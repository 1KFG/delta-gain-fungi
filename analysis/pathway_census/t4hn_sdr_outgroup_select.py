#!/usr/bin/env python3.12
"""Select a broader SDR outgroup for the t4hn_reductase placement check.

Input : hits_pfam00106.tsv  (hmmsearch --domtblout style rows written by the sbatch script, one per protein)
        refs/melanin_dhn/t4hn_reductase.faa   (t4hn references, 5 sequences)
        results/t4hn_tblastn/overlap_check/overlap_proteins.faa  (target proteins under passing tblastn hits)
        diamond blastp table (outfmt 6 qseqid sseqid evalue) of the SDR candidates vs refs + targets
Output: sdr_outgroup/outgroup_candidates.faa  (one protein per genome, not near t4hn refs or targets)
Labels: MEASURED. A candidate is excluded if any DIAMOND hit to a reference or target has evalue <= 1e-5.
Usage : t4hn_sdr_outgroup_select.py <sdr_candidates.faa> <diamond_hits.tsv> <out.faa> <n_out> <seed>
"""
import csv
import random
import sys


def read_fasta(path):
    recs, name, seq = [], None, []
    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if name is not None:
                    recs.append((name, "".join(seq)))
                name, seq = line[1:], []
            elif line:
                seq.append(line)
    if name is not None:
        recs.append((name, "".join(seq)))
    return recs


def main():
    cand_fa, hits_tsv, out_fa, n_out, seed = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]), int(sys.argv[5])
    cands = read_fasta(cand_fa)
    near = set()
    with open(hits_tsv) as fh:
        for row in csv.reader(fh, delimiter="\t"):
            if len(row) >= 3 and float(row[2]) <= 1e-5:
                near.add(row[0])
    keep = [(n, s) for n, s in cands if n.split()[0] not in near]
    print(f"SDR candidates {len(cands)}; near t4hn refs or targets (evalue <= 1e-5) {len(cands) - len(keep)}; kept {len(keep)}")
    # one protein per genome; genome ID is the prefix before the first '|' or '_' (set by the sbatch script)
    by_genome = {}
    for n, s in keep:
        gid = n.split("|")[0]
        by_genome.setdefault(gid, []).append((n, s))
    rng = random.Random(seed)
    pick = []
    for gid in sorted(by_genome):
        pick.append(rng.choice(by_genome[gid]))
    print(f"genomes with a kept candidate {len(by_genome)}")
    rng.shuffle(pick)
    pick = pick[:n_out]
    with open(out_fa, "w") as out:
        for n, s in pick:
            out.write(f">OUTSDR_{n.split()[0]}\n{s}\n")
    print(f"wrote {len(pick)} outgroup sequences to {out_fa}")


if __name__ == "__main__":
    main()
