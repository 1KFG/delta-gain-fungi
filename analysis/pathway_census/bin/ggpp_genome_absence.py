#!/usr/bin/env python3
"""Genomes without a placed protein in a placed step, by class, from assigned.PROVISIONAL.tsv files.

Usage: ggpp_genome_absence.py --taxonomy species.parquet --search-dir <dir with searched.chunk*.tsv> --assigned <file> [--assigned <file2>] --out <tsv>
Genome id = protein id prefix before the first "_" (no prefix aliases, as in the gain/loss runs). A searched genome has status
`searched`. Output columns per assigned file: class, n_searched, n_absent, frac. Prints totals. Reads plain, .gz or .zst input.
"""
import argparse, csv, glob, gzip, subprocess, sys
import pandas as pd


def lines(p):
    if p.endswith(".zst"):
        return subprocess.run(["zstd", "-dc", p], check=True, capture_output=True).stdout.decode().splitlines()
    if p.endswith(".gz"):
        return gzip.open(p, "rt").read().splitlines()
    return open(p).read().splitlines()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--taxonomy", required=True); ap.add_argument("--search-dir", required=True)
    ap.add_argument("--assigned", action="append", required=True); ap.add_argument("--out", required=True)
    a = ap.parse_args()
    searched = set()
    for f in sorted(glob.glob(f"{a.search_dir}/searched.chunk*.tsv")):
        for r in csv.DictReader((l for l in lines(f) if not l.startswith("#")), delimiter="\t"):
            if r["status"] == "searched":
                searched.add(r["locustag"])
    tax = pd.read_parquet(a.taxonomy).drop_duplicates("LOCUSTAG").set_index("LOCUSTAG")
    cls = {g: (tax.at[g, "CLASS"] if g in tax.index and pd.notna(tax.at[g, "CLASS"]) and tax.at[g, "CLASS"] else "(no class)") for g in searched}
    cols = {}
    for p in a.assigned:
        have = set()
        for l in lines(p):
            if l.startswith("#") or l.startswith("protein_id"):
                continue
            f = l.split("\t")
            if f[3] == "assigned":
                have.add(f[0].split("_")[0])
        cols[p] = have
        print(f"{p}: searched {len(searched)}; genomes with an assigned protein {len(have & searched)} (not in searched set: {len(have - searched)}); without {len(searched - have)}")
    rows = {}
    for g, c in cls.items():
        r = rows.setdefault(c, {"class_": c, "n": 0})
        r["n"] += 1
        for i, p in enumerate(a.assigned):
            r[f"absent_{i}"] = r.get(f"absent_{i}", 0) + (g not in cols[p])
    df = pd.DataFrame(rows.values()).fillna(0)
    for i in range(len(a.assigned)):
        df[f"frac_{i}"] = (df[f"absent_{i}"] / df["n"]).round(3)
    df = df.sort_values(["absent_0", "n"], ascending=False)
    df.to_csv(a.out, sep="\t", index=False)
    print("columns _0 .. _n follow the order of --assigned:", *a.assigned, sep="\n  ")


if __name__ == "__main__":
    main()
