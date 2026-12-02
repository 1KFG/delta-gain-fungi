#!/usr/bin/env python3
"""Make a module folder without one step (owner decision 2026-11-29: `xpg`, degenerate Mk fit, is not modelled and not tested in pairs).

Usage: dr_gl_drop_step.py --src <module dir with calls.tsv> --dst <new module dir> --drop xpg

Copies calls.tsv, calls_all_steps.tsv, dropped_tips.txt and steps.config.tsv from --src. Removes the columns `<step>` and
`<step>_source` and the row of the step in steps.config.tsv. The full table with every step stays in `calls_all_steps.tsv`.
Writes steps_modelled_check.tsv for the kept steps (the row of the dropped step gets modelled=0 and a note).
Plain text read and write only. `NA` is kept as text. No BASH_SOURCE.
"""
import argparse
import csv
import shutil
from pathlib import Path


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--src", required=True)
    ap.add_argument("--dst", required=True)
    ap.add_argument("--drop", required=True, nargs="+")
    a = ap.parse_args()
    src, dst = Path(a.src), Path(a.dst)
    dst.mkdir(parents=True, exist_ok=True)
    drop = set(a.drop)
    for f in ["calls_all_steps.tsv", "calls_all_steps.summary.tsv", "dropped_tips.txt"]:
        shutil.copy(src / f, dst / f)
    rows = list(csv.DictReader(open(src / "calls.tsv"), delimiter="\t"))
    cols = [c for c in rows[0] if c not in drop and not (c.endswith("_source") and c[:-7] in drop)]
    with open(dst / "calls.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)
    cfg = list(csv.DictReader(open(src / "steps.config.tsv"), delimiter="\t"))
    with open(dst / "steps.config.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["step", "source"], delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows([r for r in cfg if r["step"] not in drop])
    chk = list(csv.DictReader(open(src / "steps_modelled_check.tsv"), delimiter="\t"))
    with open(dst / "steps_modelled_check.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["step", "present", "absent", "NA", "modelled", "note"], delimiter="\t", lineterminator="\n")
        w.writeheader()
        for r in chk:
            r["note"] = "not modelled: degenerate Mk fit (owner decision 2026-11-29)" if r["step"] in drop else ""
            if r["step"] in drop:
                r["modelled"] = "0"
            w.writerow(r)
    print("kept columns:", cols[8:], "dropped:", sorted(drop))


if __name__ == "__main__":
    main()
