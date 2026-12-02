#!/usr/bin/env python3
"""Gains, losses and uncertain branches of one gain/loss set under each root in gainloss_counts.tsv (reads only; nothing is recomputed).
Writes <set-dir>/root_compare.tsv: step, model_lower_AIC (primary root), then gains/losses/uncertain under each root for that model."""
import argparse
from pathlib import Path

import pandas as pd


def compare(cnt, primary):
    rows = []
    for s in dict.fromkeys(cnt["step"]):
        c = cnt[(cnt["step"] == s) & (cnt["root"] == primary)].set_index("model")
        best = "ARD" if c.loc["ARD", "AIC"] < c.loc["ER", "AIC"] else "ER"
        row = {"step": s, "model_lower_AIC": best}
        for r in dict.fromkeys(cnt["root"]):
            x = cnt[(cnt["step"] == s) & (cnt["root"] == r) & (cnt["model"] == best)].iloc[0]
            row.update({f"gains.{r}": int(x["gains"]), f"losses.{r}": int(x["losses"]), f"uncertain.{r}": int(x["uncertain"])})
        rows.append(row)
    return pd.DataFrame(rows)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--set-dir", required=True)
    ap.add_argument("--primary", default="Blastocladiomycota")
    a = ap.parse_args()
    sd = Path(a.set_dir)
    compare(pd.read_csv(sd / "gainloss_counts.tsv", sep="\t"), a.primary).to_csv(sd / "root_compare.tsv", sep="\t", index=False)


if __name__ == "__main__":
    main()
