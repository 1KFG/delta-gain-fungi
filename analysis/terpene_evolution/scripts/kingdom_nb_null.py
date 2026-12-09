#!/usr/bin/env python3
"""Null distribution for the kingdom class effect on TPS Pfam gene counts.

Same sample and model as kingdom_nb_class_fit.py (NB2, log(contig_count) offset).
Two nulls, both by permuting class labels:
  global   : shuffle class labels across all genomes in the sample (naive null; LR ~ df expected).
  phylum   : shuffle class labels within each phylum. Classes are nested in phylum, so this null
             still carries phylum information. It tests the class effect beyond what the
             phylum-level structure alone would produce only approximately.
Observed statistic: LR = 2*(llf_class - llf_intercept).

Why no phylogeny-matched null: the tree at analysis/pathway_census/results/gainloss/
tree.noMicrosporidia.nwk has 1,608 tips, and only 1,608 of 24,352 BFD genomes are on it.

Limits: neither null removes shared ancestry. The p-values are sanity checks, not phylogenetic tests.

Output: results/kingdom_nb_null_PRELIMINARY.txt
Usage: python3 scripts/kingdom_nb_null.py [N_PERM] [global|phylum] (default 50 phylum)
"""
import os
import sys
import warnings

import numpy as np
import pandas as pd
import statsmodels.api as sm
import statsmodels.formula.api as smf

warnings.filterwarnings("ignore")
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
TABLE = os.path.join(ROOT, "results", "genome_table.tsv")
REF = "Sordariomycetes"
N_PERM = int(sys.argv[1]) if len(sys.argv) > 1 else 50
MODE = sys.argv[2] if len(sys.argv) > 2 else "phylum"
if MODE not in ("global", "phylum"):
    sys.exit("MODE must be global or phylum")
OUT = os.path.join(ROOT, "results", f"kingdom_nb_null_{MODE}_PRELIMINARY.txt")
rng = np.random.default_rng(42)


def load():
    df = pd.read_csv(TABLE, sep="\t", dtype=str, keep_default_na=False).rename(columns={"class": "cls"})
    df = df[(df.has_bfd_genes == "true") & (df.contig_count != "") & (df.cls != "")].copy()
    df["y"] = df.n_tps_pfam_genes.astype(int)
    df["contigs"] = df.contig_count.astype(float)
    df["logc"] = np.log(df.contigs)
    vc = df.cls.value_counts()
    keep = [c for c in vc[vc >= 100].index if df[df.cls == c].y.sum() >= 10]
    return df[df.cls.isin(keep)].copy()


def lr_stat(d, cls_col):
    d = d.copy()
    cats = [REF] + sorted(c for c in d[cls_col].unique() if c != REF)
    d["_c"] = pd.Categorical(d[cls_col], categories=cats)
    X = smf.glm("y ~ C(_c)", data=d, family=sm.families.Poisson(), offset=d.logc).fit().model.exog
    off = d.logc.values
    start = np.r_[np.zeros(X.shape[1]), 0.5]
    start[0] = np.log(d.y.mean() / d.contigs.mean())
    nb = sm.NegativeBinomial(d.y.values, X, offset=off).fit(start_params=start, method="bfgs",
                                                            maxiter=2000, disp=0)
    nb0 = sm.NegativeBinomial(d.y.values, np.ones((len(d), 1)), offset=off).fit(
        start_params=[start[0], 0.5], method="bfgs", maxiter=2000, disp=0)
    return 2 * (nb.llf - nb0.llf), bool(nb.mle_retvals.get("converged"))


def main():
    d = load()
    obs, conv = lr_stat(d, "cls")
    null, nonconv = [], 0
    for _ in range(N_PERM):
        shuffled = d.copy()
        if MODE == "global":
            shuffled["cls"] = rng.permutation(shuffled["cls"].values)
        else:
            for _, idx in shuffled.groupby("phylum").groups.items():
                shuffled.loc[idx, "cls"] = rng.permutation(shuffled.loc[idx, "cls"].values)
        lr, ok = lr_stat(shuffled, "cls")
        null.append(lr)
        nonconv += (not ok)
    null = np.array(null)
    p_emp = (1 + np.sum(null >= obs)) / (1 + len(null))
    lines = [
        f"PRELIMINARY: {MODE} class shuffle; NOT phylogeny-matched",
        f"genomes: {len(d)}  classes: {d.cls.nunique()}  permutations: {N_PERM}",
        f"observed LR (class effect): {obs:.1f}  observed fit converged: {conv}",
        f"null LR: median {np.median(null):.2f}, 95th pct {np.percentile(null, 95):.2f}, max {null.max():.2f}",
        f"permutation fits not converged: {nonconv}",
        f"empirical p (observed >= null): {p_emp:.3g}  (floor = {1 / (1 + N_PERM):.3g})",
    ]
    text = "\n".join(lines) + "\n"
    with open(OUT, "w") as fh:
        fh.write(text)
    print(text)


if __name__ == "__main__":
    main()
