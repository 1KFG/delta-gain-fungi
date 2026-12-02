#!/usr/bin/env python3
"""Gain and loss events of one gain/loss set by clade label (reads edge_events_primary.tsv; nothing is recomputed).

Writes <set-dir>/events_by_clade.tsv with one row per step, event (gain, loss), edge kind (tip, internal) and label
(`top_label` of the edge: the most frequent class label among the tips below it; for a tip edge it is the class of the tip):
  step, event, edge_kind, label, n_edges, n_tips_below (sum), mean_top_frac (internal edges only; 1.0 = all tips share the label)
Events are those of the model with the lower AIC (the `<step>_event` columns of the edge table, 0.8 rule).
"""
import argparse
import sys
from pathlib import Path

import pandas as pd


def by_clade(edges):
    ntip = int(edges["parent"].min()) - 1
    steps = [c[:-6] for c in edges.columns if c.endswith("_event")]
    rows = []
    e = edges.copy()
    e["edge_kind"] = ["tip" if c <= ntip else "internal" for c in e["child"]]
    e["top_label"] = e["top_label"].fillna("(no label)").replace("", "(no label)")
    for s in steps:
        for ev in ("gain", "loss"):
            x = e[e[f"{s}_event"] == ev]
            for (kind, lab), g in x.groupby(["edge_kind", "top_label"]):
                rows.append({"step": s, "event": ev, "edge_kind": kind, "label": lab, "n_edges": len(g),
                             "n_tips_below": int(g["n_tips"].sum()),
                             "mean_top_frac": round(float(g["top_frac"].mean()), 3) if kind == "internal" else ""})
    out = pd.DataFrame(rows)
    if len(out):
        out = out.sort_values(["step", "event", "edge_kind", "n_edges"], ascending=[True, True, False, False])
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--set-dir", required=True)
    a = ap.parse_args(argv)
    sd = Path(a.set_dir)
    out = by_clade(pd.read_csv(sd / "edge_events_primary.tsv", sep="\t"))
    out.to_csv(sd / "events_by_clade.tsv", sep="\t", index=False)
    print(f"{sd}: {len(out)} rows", file=sys.stderr)


if __name__ == "__main__":
    main()
