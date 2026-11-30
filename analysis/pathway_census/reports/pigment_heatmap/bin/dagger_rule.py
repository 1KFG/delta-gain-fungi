#!/usr/bin/env python3
"""Dagger rule for the pigment clade-by-step heatmaps (owner decision 2026-11-30). PROVISIONAL.

A blue step (label target or single_ref) gets the dagger if
    share = (candidate proteins labelled `assigned` in the step's assigned table, i.e. in the target)
          / (candidate proteins that were placed)
is at least THRESHOLD (0.95). A candidate is "placed" if its tree call (our_clade in assign.tsv) is not `unassigned`.
The candidate set is the set of protein_id rows of the assigned table that the heatmap uses (one row per candidate).
Grey steps (family_present, hit_only) get no dagger. The all-candidates share (denominator = every candidate row) is written as a second column.

Writes the table (--out) and, with --write-configs, the `dagger` column (yes or empty) of each steps config.
Run from analysis/pathway_census. Python 3.12, pandas. Paths are passed as arguments; no BASH_SOURCE use.
  --roots     results folders (searched in order; the `source` path of a config is relative to a root)
  --configs   steps configs; list the pathway-specific ones first, copy_matrix_steps.tsv last (its mycosporine and carotenoid rows are older copies)
Compressed (.zst) assigned tables are read through `zstd -dc`.
"""
from __future__ import annotations

import argparse
import io
import subprocess
from pathlib import Path

import pandas as pd

THRESHOLD = 0.95
BLUE = ("target", "single_ref")


def read_tsv(p: Path) -> pd.DataFrame:
    if str(p).endswith(".zst"):
        return pd.read_csv(io.BytesIO(subprocess.run(["zstd", "-dc", str(p)], check=True, capture_output=True).stdout), sep="\t", comment="#", low_memory=False)
    return pd.read_csv(p, sep="\t", comment="#", low_memory=False)


def find(roots, rel):
    for r in roots:
        p = Path(r) / rel
        if p.exists():
            return p
    raise FileNotFoundError(rel)


def assign_path(assigned: Path, step: str, src: str) -> Path:
    d = assigned.parent
    a = d / f"assign.{step}.tsv"  # joint PKS tree: one assign file per step
    return a if a.exists() else d / "assign.tsv"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--configs", nargs="+", required=True)
    ap.add_argument("--roots", nargs="+", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--mco-abr1-record", default="step5/melanin_dhn/mco_abr1/assigned.PROVISIONAL.tsv",
                    help="record table of mco_abr1 (1,918 candidates). The relabelled table (254 Fet3 dual-hit proteins removed from the target) is the numerator; "
                         "the 254 stay in the candidate set (decision of this run: the candidate table did not change, only the label of 254 rows)")
    ap.add_argument("--write-configs", action="store_true")
    a = ap.parse_args()
    rows = []
    cfgs = {}
    done = set()  # (pathway_set, step) already computed from an earlier config; list the specific configs first
    for c in a.configs:
        cfg = pd.read_csv(c, sep="\t", dtype=str, keep_default_na=False)
        cfgs[c] = cfg
        for _, s in cfg.iterrows():
            if s.label not in BLUE or (s.pathway_set, s.step) in done:
                continue
            done.add((s.pathway_set, s.step))
            src = s.source
            p = find(a.roots, src)
            asg = read_tsv(p)
            asg = asg.drop_duplicates("protein_id")
            if "relabel" in src:
                rec = find(a.roots, a.mco_abr1_record)
                ap_ = assign_path(rec, s.step, src)
                n_target_override = int((asg.label == "assigned").sum())
                asg = read_tsv(rec).drop_duplicates("protein_id")
            else:
                ap_ = assign_path(p, s.step, src)
                n_target_override = None
            cl = read_tsv(ap_).drop_duplicates("query").set_index("query").our_clade
            cand = asg.protein_id
            call = cl.reindex(cand.values)
            n_cand = len(asg)
            n_target = n_target_override if n_target_override is not None else int((asg.label == "assigned").sum())
            n_placed = int((call.notna() & (call != "unassigned")).sum())
            n_nocall = int(call.isna().sum())
            share = n_target / n_placed if n_placed else float("nan")
            rows.append(dict(pathway_set=s.pathway_set, step=s.step, label=s.label, source_file=src, assign_file=str(ap_.name),
                             candidates=n_cand, candidates_without_assign_row=n_nocall, placed=n_placed, target=n_target,
                             share_of_placed=round(share, 5), share_of_all_candidates=round(n_target / n_cand, 5),
                             dagger="yes" if share >= THRESHOLD else ""))
    t = pd.DataFrame(rows)
    Path(a.out).parent.mkdir(parents=True, exist_ok=True)
    t.to_csv(a.out, sep="\t", index=False)
    print(t.to_string(index=False))
    if a.write_configs:
        d = {(r.pathway_set, r.step): r.dagger for r in t.itertuples()}
        for c, cfg in cfgs.items():
            cfg["dagger"] = [d.get((r.pathway_set, r.step), "") for r in cfg.itertuples()]
            cfg.to_csv(c, sep="\t", index=False)


if __name__ == "__main__":
    main()
