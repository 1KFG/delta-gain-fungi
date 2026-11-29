#!/usr/bin/env python3
"""Keep in calls.tsv only the steps that can be modelled: at least --min-state tips present and at least --min-state tips absent
(among tips with data). Removed steps go to unmodelled_steps.tsv with their counts. PROPOSED rule, same minimum as the
melanin run (5 present tips); the absent minimum is added because a step with no absent tip has no loss to estimate.
The original file is kept as calls_before_filter.tsv. `NA` is read as text, not as missing.
"""
import argparse
import csv
from pathlib import Path


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--calls", required=True)
    ap.add_argument("--min-state", type=int, default=5)
    a = ap.parse_args()
    p = Path(a.calls)
    rows = list(csv.DictReader(open(p), delimiter="\t"))
    cols = list(rows[0])
    steps = [c[:-7] for c in cols if c.endswith("_source")]
    drop, rep = set(), []
    for s in steps:
        v = [r[s] for r in rows]
        n1, n0, na = v.count("1"), v.count("0"), v.count("NA")
        keep = n1 >= a.min_state and n0 >= a.min_state
        rep.append({"step": s, "present": n1, "absent": n0, "NA": na, "modelled": int(keep)})
        if not keep:
            drop.add(s)
    p.rename(p.with_name("calls_before_filter.tsv"))
    keepcols = [c for c in cols if c not in drop and not (c.endswith("_source") and c[:-7] in drop)]
    with open(p, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=keepcols, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)
    with open(p.with_name("steps_modelled_check.tsv"), "w") as fh:
        fh.write("step\tpresent\tabsent\tNA\tmodelled\n")
        for r in rep:
            fh.write("\t".join(str(r[k]) for k in ["step", "present", "absent", "NA", "modelled"]) + "\n")
    print(p, "dropped:", sorted(drop))


if __name__ == "__main__":
    main()
