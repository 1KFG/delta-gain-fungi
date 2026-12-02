#!/usr/bin/env python3
"""Sensitivity table for the gain/loss run of `mco_abr1`: remove proteins that also have a ferroxidase_fet3 candidate row.

Owner ruling of 2026-11-27: the Fet3 hits near ABR1 do not count as MCO-ABR1 type. 254 of the 1,915 assigned `mco_abr1` proteins also hit
the Fet3 HMM. The main run keeps them (they are rows of the mco_abr1 candidate set). This script writes calls.tsv for one step,
`mco_abr1_no_fet3dual`, in which a genome has a call only if it has an assigned mco_abr1 protein without a Fet3 candidate row.
Usage: sens_mco_abr1_no_fet3.py --root analysis/pathway_census --calls results/gainloss/metals/calls.tsv --out-dir <dir>
"""
import argparse
import glob
import io
import subprocess
from pathlib import Path

import pandas as pd


def read_tsv(path, **kw):
    p = str(path)
    t = subprocess.run(["zstd", "-dc", p], check=True, capture_output=True).stdout.decode() if p.endswith(".zst") else Path(p).read_text()
    return pd.read_csv(io.StringIO("\n".join(l for l in t.splitlines() if not l.startswith("#"))), sep="\t", dtype=str, keep_default_na=False, **kw)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--root", required=True)
    ap.add_argument("--calls", required=True)
    ap.add_argument("--out-dir", required=True)
    a = ap.parse_args()
    root = Path(a.root)
    fet = set()
    for f in sorted(glob.glob(str(root / "results/search/ros_metal_full/candidates.chunk*.tsv.zst"))):
        d = read_tsv(f)
        fet |= set(d.loc[d["step_id"] == "ferroxidase_fet3", "protein_id"])
    al = read_tsv(root / "prefix_aliases.ros_metal.tsv")
    amap = dict(zip(al["alias_prefix"], al["locustag"]))
    asg = read_tsv(root / "results/step5/ros_metal/mco2_joint/assigned.mco_abr1.PROVISIONAL.tsv")
    asg = asg[(asg["label"] == "assigned") & ~asg["protein_id"].isin(fet)]
    genomes = {amap.get(p.split("_")[0], p.split("_")[0]) for p in asg["protein_id"]}
    c = read_tsv(a.calls)
    keep = [x for x in c.columns if not x.endswith("_source") and x not in ("ccs1", "pca1_cd_atpase", "nrps_fusarinine_type", "nrps_coprinoferrin_type", "laccase_abr2", "mco_abr1")]
    out = c[keep].copy()
    was = c["mco_abr1"]
    out["mco_abr1_no_fet3dual"] = ["NA" if w == "NA" else ("1" if g in genomes else "0") for w, g in zip(was, c["locustag"])]
    out["mco_abr1_no_fet3dual_source"] = "placed"
    Path(a.out_dir).mkdir(parents=True, exist_ok=True)
    out.to_csv(Path(a.out_dir) / "calls.tsv", sep="\t", index=False)
    print("fet3 proteins", len(fet), "genomes with a call", len(genomes), "tips present", (out["mco_abr1_no_fet3dual"] == "1").sum(), "of", (was == "1").sum())


if __name__ == "__main__":
    main()
