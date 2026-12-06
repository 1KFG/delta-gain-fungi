#!/usr/bin/env python3
"""PRELIMINARY kingdom-wide class model for Terpene_syn (TPS) Pfam gene counts per genome.

Input:  results/genome_table.tsv (from build_genome_table.sql)
Output: results/kingdom_nb_class_fit_PRELIMINARY.txt (stdout is also printed)

Model: NB2 GLM, y = TPS Pfam genes per genome, log(contig_count) offset, class as factor.
Reference class: Sordariomycetes.
Sample: has_bfd_genes == true, class assigned, class has >= 100 genomes and >= 10 TPS genes.

Limits (state with any number from this script):
  - Genomes are not independent. No phylogeny-matched null is applied yet, so the LR p-value
    overstates evidence.
  - Rebuilding BFD tables change gene counts. Rerun after the rebuild is stable.
  - Classes with fewer than 100 genomes are excluded.
"""
import os
import warnings

import numpy as np
import pandas as pd
import statsmodels.api as sm
import statsmodels.formula.api as smf
from scipy.stats import chi2

warnings.filterwarnings("ignore")
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
TABLE = os.path.join(ROOT, "results", "genome_table.tsv")
OUT = os.path.join(ROOT, "results", "kingdom_nb_class_fit_PRELIMINARY.txt")
REF = "Sordariomycetes"


def main():
    df = pd.read_csv(TABLE, sep="\t", dtype=str, keep_default_na=False).rename(columns={"class": "cls"})
    df = df[(df.has_bfd_genes == "true") & (df.contig_count != "") & (df.cls != "")].copy()
    df["y"] = df.n_tps_pfam_genes.astype(int)
    df["contigs"] = df.contig_count.astype(float)
    df["logc"] = np.log(df.contigs)
    vc = df.cls.value_counts()
    keep = [c for c in vc[vc >= 100].index if df[df.cls == c].y.sum() >= 10]
    d = df[df.cls.isin(keep)].copy()
    d["cls"] = pd.Categorical(d.cls, categories=[REF] + [c for c in keep if c != REF])

    pm = smf.glm("y ~ C(cls)", data=d, family=sm.families.Poisson(), offset=d.logc).fit()
    off = d.logc.values
    nb = sm.NegativeBinomial(d.y.values, pm.model.exog, offset=off).fit(
        start_params=np.r_[pm.params.values, 0.5], method="bfgs", maxiter=2000, disp=0)
    nb0 = sm.NegativeBinomial(d.y.values, np.ones((len(d), 1)), offset=off).fit(
        start_params=[pm.params.iloc[0], 0.5], method="bfgs", maxiter=2000, disp=0)
    lr = 2 * (nb.llf - nb0.llf)
    names = list(pm.model.exog_names)

    lines = [
        "PRELIMINARY: rerun after BFD rebuild settles; not phylogeny-controlled",
        f"genomes in fit: {len(d)}  classes: {len(keep)}",
        f"Poisson deviance/df: {pm.deviance / pm.df_resid:.2f} (overdispersed)",
        f"NB2 converged: {nb.mle_retvals.get('converged')}  alpha: {np.exp(nb.params[-1]):.3f}",
        f"LR class vs intercept-only NB: {lr:.1f}, df={len(keep) - 1}, p={chi2.sf(lr, len(keep) - 1):.3g}",
        "",
        "class\tgenomes\tobs_TPS_per_1000_contigs\tNB_RR_vs_ref\t95CI",
    ]
    for c in keep:
        s = d[d.cls == c]
        if c == REF:
            rr, lo, hi = 1.0, 1.0, 1.0
        else:
            j = names.index(f"C(cls)[T.{c}]")
            b, se = nb.params[j], nb.bse[j]
            rr, lo, hi = np.exp(b), np.exp(b - 1.96 * se), np.exp(b + 1.96 * se)
        obs = 1000 * s.y.sum() / s.contigs.sum()
        lines.append(f"{c}\t{len(s)}\t{obs:.2f}\t{rr:.2f}\t[{lo:.2f}, {hi:.2f}]")
    text = "\n".join(lines) + "\n"
    with open(OUT, "w") as fh:
        fh.write(text)
    print(text)


if __name__ == "__main__":
    main()
