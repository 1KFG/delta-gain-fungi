#!/usr/bin/env python3.12
"""Tables for the DNA repair gain/loss section of the report draft (PROVISIONAL). Reads the module folders, recomputes nothing.

Usage (cwd analysis/pathway_census): dr_gl_tables.py --gl results/gainloss/dna_repair --out results/gainloss/dna_repair/report_tables [--ner-before dna_repair_ner_withxpg]

Writes into --out:
  gl_steps.tsv           one row per modelled step (44 steps; xpg is not modelled) from summary_steps.tsv of each module
  gl_pairs_sig.tsv       pairs with q < 0.05 on all edges, matched-null variant of the module
  gl_bh_families.tsv     per module: pair-by-type rows (BH family size) and rows with q < 0.05, all edges and internal edges
  gl_bh_ner_before_after.tsv  the same numbers for the ner module with xpg (before) and without xpg (after)
  gl_totals.tsv          sums over modelled steps
Matched variant: asr_match0.1 for nhej and tls (owner decision 2026-11-29), stationary_match0.1 for the other modules.
"""
import argparse
from pathlib import Path

import pandas as pd

MODULES = ["dna_damage_sensing_checkpoint", "dna_repair_ber", "dna_repair_hr", "dna_repair_mmr", "dna_repair_ner",
           "dna_repair_nhej", "dna_repair_tls", "dna_repair_uv_direct"]
ASR = {"dna_repair_nhej", "dna_repair_tls"}


def variant(mod):
    return "asr_match0.1" if mod in ASR else "stationary_match0.1"


def families(d, v):
    x = pd.read_csv(d / "summary_pairs.tsv", sep="\t")
    qa, qi = f"q.{v}.all_edges", f"q.{v}.internal_edges"
    return {"rows": len(x), "rows_with_null": int(x[qa].notna().sum()), "q_lt_0.05_all": int((x[qa] < 0.05).sum()),
            "q_lt_0.05_internal": int((x[qi] < 0.05).sum()), "co_loss_all": int(((x[qa] < 0.05) & (x["type"] == "loss_loss")).sum()),
            "co_gain_all": int(((x[qa] < 0.05) & (x["type"] == "gain_gain")).sum())}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--gl", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--ner-before", default="dna_repair_ner_withxpg")
    a = ap.parse_args()
    gl, out = Path(a.gl), Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    steps, sig, fam = [], [], []
    for m in MODULES:
        s = pd.read_csv(gl / m / "summary_steps.tsv", sep="\t")
        s.insert(0, "module", m)
        steps.append(s)
        v = variant(m)
        x = pd.read_csv(gl / m / "summary_pairs.tsv", sep="\t")
        qa = f"q.{v}.all_edges"
        h = x[x[qa] < 0.05].copy()
        h.insert(0, "module", m)
        cols = ["module", "step_a", "step_b", "type", f"observed.{v}.all_edges", f"null_mean.{v}.all_edges", f"p.{v}.all_edges", qa,
                f"observed.{v}.internal_edges", f"null_mean.{v}.internal_edges", f"q.{v}.internal_edges"]
        sig.append(h[cols].set_axis(["module", "step_a", "step_b", "type", "obs_all", "null_mean_all", "p_all", "q_all", "obs_internal",
                                     "null_mean_internal", "q_internal"], axis=1))
        fam.append({"module": m, "variant": v, **families(gl / m, v)})
    st = pd.concat(steps)
    st["near_universal_ge95"] = st["prevalence"] >= 0.95
    st.to_csv(out / "gl_steps.tsv", sep="\t", index=False)
    pd.concat(sig).to_csv(out / "gl_pairs_sig.tsv", sep="\t", index=False)
    f = pd.DataFrame(fam)
    f.to_csv(out / "gl_bh_families.tsv", sep="\t", index=False)
    ba = []
    bdir = gl / a.ner_before
    if bdir.exists():
        ba.append({"set": "ner with xpg (before)", "variant": "stationary_match0.1", **families(bdir, "stationary_match0.1")})
    ba.append({"set": "ner without xpg (after)", "variant": "stationary_match0.1", **families(gl / "dna_repair_ner", "stationary_match0.1")})
    pd.DataFrame(ba).to_csv(out / "gl_bh_ner_before_after.tsv", sep="\t", index=False)
    tot = {"steps": len(st), "gains": int(st.gains.sum()), "gains_tip": int(st.gains_tip.sum()), "gains_internal": int(st.gains_internal.sum()),
           "losses": int(st.losses.sum()), "losses_tip": int(st.losses_tip.sum()), "losses_internal": int(st.losses_internal.sum()),
           "uncertain": int(st.uncertain.sum()), "n_ARD_lower": int((st.model_lower_AIC == "ARD").sum()),
           "n_ER_lower": int((st.model_lower_AIC == "ER").sum()), "steps_0_gains": int((st.gains == 0).sum()),
           "steps_losses_gt_gains": int((st.losses > st.gains).sum()), "q_lt_0.05_all_total": int(f["q_lt_0.05_all"].sum()),
           "rows_total": int(f["rows"].sum())}
    pd.DataFrame([tot]).to_csv(out / "gl_totals.tsv", sep="\t", index=False)
    print(pd.DataFrame([tot]).T.to_string())


if __name__ == "__main__":
    main()
