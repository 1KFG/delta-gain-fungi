#!/usr/bin/env python3
"""Recount the presence rules of REPORT section 6 under the stability-rule labels of 2026-11-29. PROVISIONAL.

Input: per-genome table of build_genome_calls.py (it must have been built from reports/melanin/bin/steps.tsv with the Fet3-filtered mco_abr1).
Output: genome_calls.relabel.tsv with the rule columns recomputed from placed steps only. ayg1, t4hn_reductase and tyrosinase are family present
(not placed): they are left out of D_any, the route rules, L_any, L_dopa and L_route. D_pks, D_hit_any and L_hit_any keep their definitions.
Then run reports/melanin/bin/summarise_calls.py on the output (it reads the rule columns by name).
The rules are PROPOSED. Which rule is the headline now is an owner decision (L_route has no tyrosinase left).
Usage: relabel_rules.py --calls genome_calls.tsv --out genome_calls.relabel.tsv
"""
import argparse

import pandas as pd

DHN_PKS = ["thn_synthase", "hexaketide_pks", "heptaketide_pks"]
DHN_PLACED = DHN_PKS + ["t3hn_reductase", "scytalone_dehydratase", "laccase_abr2", "mco_abr1"]
ROUTES = {"pks_thn": ["thn_synthase", "scytalone_dehydratase", "t3hn_reductase"],
          "pks_hexaketide": ["hexaketide_pks", "scytalone_dehydratase", "t3hn_reductase"],
          "pks_heptaketide": ["heptaketide_pks", "scytalone_dehydratase", "t3hn_reductase"]}
L_PLACED = ["laccase_diphenol", "aspulvinone_e_synthase", "asp_melanin_tyrosinase"]


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--calls", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    d = pd.read_csv(a.calls, sep="\t", na_values="NA", keep_default_na=False)
    ok = d.searched == 1
    s = d[ok].copy()
    for c in DHN_PLACED + L_PLACED + ["tyrosinase"]:
        s[c] = s[c].astype(int)
    new = pd.DataFrame(index=s.index)
    new["D_any"] = (s[DHN_PLACED].sum(axis=1) > 0).astype(int)
    new["D_pks"] = (s[DHN_PKS].sum(axis=1) > 0).astype(int)
    route_ok = pd.Series(False, index=s.index)
    for k, st in ROUTES.items():
        r = s[st].sum(axis=1) == len(st)
        new["route_" + k] = r.astype(int)
        route_ok |= r
    new["D_route"] = route_ok.astype(int)
    new["D_route_ox"] = (route_ok & (s[["laccase_abr2", "mco_abr1"]].sum(axis=1) > 0)).astype(int)
    new["L_any"] = (s[L_PLACED].sum(axis=1) > 0).astype(int)
    new["L_dopa"] = s["laccase_diphenol"]
    new["L_tyr"] = s["tyrosinase"]  # family present; kept only as a contrast column
    new["L_route"] = ((s["laccase_diphenol"] == 1) | ((s["aspulvinone_e_synthase"] == 1) & (s["asp_melanin_tyrosinase"] == 1))).astype(int)
    new["L_nontyr"] = new["L_route"]
    for c in new.columns:
        d[c] = pd.NA
        d.loc[ok, c] = new[c].values
    d.to_csv(a.out, sep="\t", index=False, na_rep="NA")
    print({c: int(new[c].sum()) for c in new.columns}, "searched", len(s))


if __name__ == "__main__":
    main()
