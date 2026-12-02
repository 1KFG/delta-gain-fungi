#!/usr/bin/env python3.12
"""Cut the KS+KS_C region of PKS proteins from an hmmsearch --domtblout file (PROVISIONAL).

Rule (docs/superpowers/notes/2026-11-29-pks-ks-tree-rules.md, section 5): from the first PF00109 (KS) envelope start to the last
PF02801 (KS_C) envelope end, plus a flank (default 20 residues each side), clamped to the protein ends. Hits are those the domtblout holds
(run hmmsearch with -E 1e-5 --domE 1e-5). A protein needs at least one KS hit and one KS_C hit whose end is after the first KS start.

Usage:
  ks_cut.py --domtbl DOMTBL --fasta FASTA [FASTA ...] --out-fasta OUT.faa --out-coords OUT.tsv [--flank 20] [--ids ids.txt]
FASTA files may be plain or .gz/.zst. With --ids only those ids are cut. The coords file has one row per cut protein plus the KS score columns.
Rows that cannot be cut go to OUT.tsv.fail (reason column)."""
import argparse
import gzip
import io
import subprocess
import sys
from collections import defaultdict


def open_text(p):
    if p.endswith(".gz"):
        return gzip.open(p, "rt")
    if p.endswith(".zst"):
        return io.StringIO(subprocess.run(["zstd", "-dc", p], check=True, capture_output=True).stdout.decode())
    return open(p)


def read_fasta(paths, want=None):
    seqs = {}
    for p in paths:
        name, buf = None, []
        with open_text(p) as fh:
            for line in fh:
                if line.startswith(">"):
                    if name is not None and (want is None or name in want):
                        seqs[name] = "".join(buf)
                    name, buf = line[1:].split()[0], []
                else:
                    buf.append(line.strip())
            if name is not None and (want is None or name in want):
                seqs[name] = "".join(buf)
    return seqs


def parse_domtbl(path):
    """{protein: {'KS': [(env_from, env_to, dom_score)], 'KSC': [...]}} from a domtblout of the two Pfam models."""
    out = defaultdict(lambda: {"KS": [], "KSC": []})
    with open(path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.split()
            acc = f[4]
            key = "KS" if acc.startswith("PF00109") else "KSC" if acc.startswith("PF02801") else None
            if key is None:
                continue
            out[f[0]][key].append((int(f[19]), int(f[20]), float(f[13])))
    return out


def cut_region(hits, length, flank):
    """Return (start, end, ks_from, ksc_to) or raise ValueError."""
    ks, ksc = hits["KS"], hits["KSC"]
    if not ks:
        raise ValueError("no_KS_hit")
    if not ksc:
        raise ValueError("no_KS_C_hit")
    ks_from = min(a for a, _, _ in ks)
    ksc_to = max(b for _, b, _ in ksc)
    if ksc_to <= ks_from:
        raise ValueError("KS_C_not_after_KS")
    return max(1, ks_from - flank), min(length, ksc_to + flank), ks_from, ksc_to


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--domtbl", required=True)
    ap.add_argument("--fasta", nargs="+", required=True)
    ap.add_argument("--out-fasta", required=True)
    ap.add_argument("--out-coords", required=True)
    ap.add_argument("--flank", type=int, default=20)
    ap.add_argument("--ids")
    a = ap.parse_args()
    want = {l.strip() for l in open(a.ids) if l.strip()} if a.ids else None
    hits = parse_domtbl(a.domtbl)
    seqs = read_fasta(a.fasta, want)
    fails = []
    n = 0
    with open(a.out_fasta, "w") as fo, open(a.out_coords, "w") as fc:
        fc.write("protein_id\tprotein_length\tks_from\tksc_to\tcut_from\tcut_to\tcut_length\tn_ks_hits\tn_ksc_hits\tbest_ks_score\tbest_ksc_score\n")
        for pid in (sorted(want) if want else sorted(seqs)):
            if pid not in seqs:
                fails.append((pid, "id_not_in_fasta"))
                continue
            h = hits.get(pid, {"KS": [], "KSC": []})
            try:
                s, e, kf, kt = cut_region(h, len(seqs[pid]), a.flank)
            except ValueError as exc:
                fails.append((pid, str(exc)))
                continue
            sub = seqs[pid][s - 1:e]
            fo.write(f">{pid}\n")
            for i in range(0, len(sub), 80):
                fo.write(sub[i:i + 80] + "\n")
            fc.write("\t".join(map(str, [pid, len(seqs[pid]), kf, kt, s, e, len(sub), len(h["KS"]), len(h["KSC"]),
                                         max(x[2] for x in h["KS"]), max(x[2] for x in h["KSC"])])) + "\n")
            n += 1
    with open(a.out_coords + ".fail", "w") as ff:
        ff.write("protein_id\treason\n")
        for pid, why in fails:
            ff.write(f"{pid}\t{why}\n")
    print(f"cut {n}, failed {len(fails)}", file=sys.stderr)


if __name__ == "__main__":
    main()
