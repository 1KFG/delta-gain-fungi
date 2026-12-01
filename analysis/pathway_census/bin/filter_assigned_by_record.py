#!/usr/bin/env python3
"""Remove the proteins listed in a record file from an assigned.*.tsv (plain, .gz or .zst) and write the result as .zst.

Used for the owner ruling of 2026-11-29: the 254 Fet3 dual-hit proteins are not MCO-ABR1 type. The record file is
`mco_abr1_fet3_dual_removed.tsv` (protein_id, step_id, support, label, genome) of the metals run. Rows are removed by
protein_id and step_id. Header comment lines (starting with `#`) are kept. Prints the counts.
Usage: filter_assigned_by_record.py --assigned A.tsv --record R.tsv --step mco_abr1 --out A.filtered.tsv.zst
"""
import argparse
import csv
import gzip
import io
import subprocess
import sys
from pathlib import Path


def read_text(path):
    p = str(path)
    if p.endswith(".zst"):
        return subprocess.run(["zstd", "-dc", p], check=True, capture_output=True).stdout.decode()
    if p.endswith(".gz"):
        with gzip.open(p, "rt") as fh:
            return fh.read()
    return Path(p).read_text()


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--assigned", required=True)
    ap.add_argument("--record", required=True)
    ap.add_argument("--step", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    rec = {r["protein_id"] for r in csv.DictReader(io.StringIO(read_text(a.record)), delimiter="\t") if r["step_id"] == a.step}
    lines = read_text(a.assigned).splitlines()
    head = [l for l in lines if l.startswith("#")]
    body = [l for l in lines if l.strip() and not l.startswith("#")]
    cols = body[0].split("\t")
    ip, istep, ilab = cols.index("protein_id"), cols.index("step_id"), cols.index("label")
    keep, removed, n_assigned_before, n_assigned_after = [body[0]], 0, 0, 0
    for l in body[1:]:
        f = l.split("\t")
        if f[ilab] == "assigned":
            n_assigned_before += 1
        if f[istep] == a.step and f[ip] in rec:
            removed += 1
            continue
        if f[ilab] == "assigned":
            n_assigned_after += 1
        keep.append(l)
    head.append(f"# {len(rec)} proteins of the record file removed (owner ruling 2026-11-29, Fet3 dual hits); {removed} rows removed")
    out = Path(a.out)
    plain = out.with_suffix("") if out.suffix == ".zst" else out
    plain.write_text("\n".join(head + keep) + "\n")
    if out.suffix == ".zst":
        subprocess.run(["zstd", "-q", "-f", "-T2", "--rm", str(plain), "-o", str(out)], check=True)
    print(f"record proteins {len(rec)}; rows removed {removed}; assigned rows before {n_assigned_before}, after {n_assigned_after}", file=sys.stderr)
    if removed != len(rec):
        sys.exit("ERROR: not every record protein was found in the assigned file")


if __name__ == "__main__":
    main()
