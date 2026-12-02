#!/usr/bin/env python3
"""Recount, from files, every number of the manual items of the melanin REPORT.md (PROVISIONAL).

Reads (read only):
  <pc>/reports/melanin/tables_relabel/*.tsv        tables of the stability-rule labels
  <pc>/reports/melanin/bin/steps.tsv               step roles
  <pc>/prefix_aliases.tsv                          the six alias genomes
  <pc>/results/search/melanin_myco_full/           searched.chunk*.tsv (n_proteins, n_bad_id_prefix), summary.txt, candidates.chunk*.zst
  <pc>/results/step5/other_steps_summary{,.v2,.allplace}.tsv   candidates and calls per placement run
  --calls  genome_calls.relabel.tsv (build_genome_calls.py then relabel_rules.py; run_dry.sh makes it in $SCRATCH)
  Fungi_BFD_runs/seqdb/proteins/<xx>/<locustag>.proteins.fa.gz   protein ids of the seqdb copy
Writes into --out-dir: numbers.json (each value with its source) and route_gap_placed.tsv.
Run with /usr/bin/python3.12. Absolute paths only.
Usage: recount_melanin_manual.py --pc <analysis/pathway_census> --calls genome_calls.relabel.tsv --out-dir DIR
"""
import argparse
import glob
import gzip
import hashlib
import json
import subprocess
from pathlib import Path

import pandas as pd

BFD_RUNS = "/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs"


def zread(path):
    path = str(path)
    if path.endswith(".zst"):
        return subprocess.run(["zstd", "-dc", path], check=True, capture_output=True, text=True).stdout
    if path.endswith(".gz"):
        with gzip.open(path, "rt") as fh:
            return fh.read()
    return Path(path).read_text()


def fa_ids(path):
    return [l[1:].split()[0] for l in zread(path).splitlines() if l.startswith(">")]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--pc", required=True)
    ap.add_argument("--calls", required=True)
    ap.add_argument("--out-dir", required=True)
    a = ap.parse_args()
    pc = Path(a.pc)
    T = pc / "reports/melanin/tables_relabel"
    out = Path(a.out_dir)
    out.mkdir(parents=True, exist_ok=True)
    N = {}

    # ---- 6.3 by clade -----------------------------------------------------------------------------------------------
    k = pd.read_csv(T / "four_class_by_class.tsv", sep="\t")
    kw = pd.read_csv(T / "four_class_by_class.D_any.L_any.tsv", sep="\t")
    o = pd.read_csv(T / "four_class_by_order.tsv", sep="\t")
    ph = pd.read_csv(T / "four_class_by_phylum.tsv", sep="\t")
    k7 = k[k.n_species >= 20].sort_values("n_species", ascending=False)  # rows of Table 7b (block four_class)
    kw7 = kw[kw.n_species >= 20].sort_values("n_species", ascending=False)
    rec = lambda d, col: [[r.CLASS, int(r[col]), int(r.n_species)] for _, r in d.iterrows() if r[col] > 0]
    N["classes_7b"] = {"n_classes": len(k7), "species_in_7b": int(k7.n_species.sum()), "species_total": 7387,
                       "source": "tables_relabel/four_class_by_class.tsv, rows with n_species >= 20"}
    N["dhn_only_classes"] = {"rows": rec(k7, "species_DHN_only"), "n_zero": int((k7.species_DHN_only == 0).sum()),
                             "source": "tables_relabel/four_class_by_class.tsv species_DHN_only (headline D_pks / L_route)"}
    N["ldopa_only_classes"] = {"rows": rec(k7, "species_LDOPA_only"), "n_zero": int((k7.species_LDOPA_only == 0).sum()),
                               "source": "tables_relabel/four_class_by_class.tsv species_LDOPA_only"}
    N["both_headline"] = {"species_both_in_7b": int(k7.species_both.sum()), "genomes_both_in_7b": int(k7.genome_both.sum()),
                          "species_both_orders": int(o.species_both.sum()), "genomes_both_orders": int(o.genome_both.sum()),
                          "source": "tables_relabel/four_class_by_class.tsv, four_class_by_order.tsv (all rows)"}
    N["both_wide_classes"] = {"rows": rec(kw7, "species_both"),
                              "source": "tables_relabel/four_class_by_class.D_any.L_any.tsv species_both (wide rule, 7b classes)"}
    allneither = k7[k7.species_neither == k7.n_species].sort_values("n_species", ascending=False)
    N["neither_all_classes"] = {"n": len(allneither), "top5": [[r.CLASS, int(r.n_species)] for _, r in allneither.head(5).iterrows()],
                                "source": "tables_relabel/four_class_by_class.tsv, classes with species_neither == n_species"}
    b = ph[ph.PHYLUM == "Basidiomycota"].iloc[0]
    sp = pd.read_csv(T / "step_presence_by_phylum.tsv", sep="\t")
    bs = sp[sp.PHYLUM == "Basidiomycota"].iloc[0]
    N["basidiomycota"] = {"n_species": int(b.n_species), "n_genomes": int(b.n_genomes), "sp_ldopa_only": int(b.species_LDOPA_only),
                          "sp_dhn_only": int(b.species_DHN_only), "sp_both": int(b.species_both),
                          "pks_placed_genomes": {s: int(bs[s]) for s in ("thn_synthase", "hexaketide_pks", "heptaketide_pks")},
                          "source": "tables_relabel/four_class_by_phylum.tsv, step_presence_by_phylum.tsv"}
    # Table 7d (block dominant): classes with n_species >= 20, orders with n_species >= 50, label "(no label)" left out
    dom = {}
    share = {}
    for rank, key, d, mn in (("class", "CLASS", k, 20), ("order", "ORDER", o, 50)):
        dd = d[(d.n_species >= mn) & (d[key] != "(no label)")].copy()
        for lab, col in (("DHN only", "species_DHN_only"), ("L-DOPA only", "species_LDOPA_only"), ("both", "species_both")):
            hit = dd[dd[col] / dd.n_species >= 0.9]
            dom[f"{lab}/{rank}"] = [[r[key], int(r[col]), int(r.n_species)] for _, r in hit.sort_values("n_species", ascending=False).iterrows()]
        top = dd.assign(sh=dd.species_DHN_only / dd.n_species).sort_values("sh", ascending=False).iloc[0]
        share[rank] = [top[key], int(top.species_DHN_only), int(top.n_species), round(100 * float(top.sh), 1)]
    N["dominant_7d"] = {"groups_at_90": dom, "largest_dhn_only_share": share,
                        "source": "tables_relabel/four_class_by_class.tsv (n_species >= 20), four_class_by_order.tsv (n_species >= 50), no-label rows left out"}

    # ---- section 3, the six alias genomes -------------------------------------------------------------------------------
    al = pd.read_csv(pc / "prefix_aliases.tsv", sep="\t", dtype=str, keep_default_na=False)
    sdir = pc / "results/search/melanin_myco_full"
    chunk = pd.concat([pd.read_csv(f, sep="\t", comment="#") for f in sorted(glob.glob(str(sdir / "searched.chunk*.tsv")))])
    summ = (sdir / "summary.txt").read_text()
    alias_rows = []
    for r in al.itertuples():
        c = chunk[chunk.locustag == r.locustag].iloc[0]
        cur = fa_ids(r.proteins_path)
        cur_prefix = {i[:8] for i in cur}
        h = hashlib.sha1(r.locustag.encode()).hexdigest()[:2]
        sq = Path(BFD_RUNS) / "seqdb/proteins" / h / f"{r.locustag}.proteins.fa.gz"
        sq_ids = fa_ids(sq) if sq.exists() else []
        alias_rows.append({"locustag": r.locustag, "alias_prefix": r.alias_prefix, "species": r.species,
                           "searched_n_proteins": int(c.n_proteins), "searched_n_bad_id_prefix": int(c.n_bad_id_prefix),
                           "current_file_ids": len(cur), "current_file_prefix": sorted(cur_prefix),
                           "seqdb_ids": len(sq_ids), "seqdb_prefix": sorted({i[:8] for i in sq_ids}),
                           "file_mtime_in_alias_table": r.file_mtime})
    bad = [x for x in alias_rows if x["searched_n_bad_id_prefix"] > 0]
    ok = [x for x in alias_rows if x["searched_n_bad_id_prefix"] == 0]
    N["alias"] = {"rows": alias_rows, "n_alias_rows": len(alias_rows),
                  "bad_prefix_genomes": [x["locustag"] for x in bad], "bad_prefix_proteins": sum(x["searched_n_bad_id_prefix"] for x in bad),
                  "summary_txt_bad_id_prefixes": int(summ.split("bad id prefixes")[1].split()[0]),
                  "current_files_ids_of_bad_prefix_genomes": sum(x["current_file_ids"] for x in bad),
                  "searched_with_table_prefix": [[x["locustag"], x["searched_n_proteins"]] for x in ok],
                  "searched_proteins_six": sum(x["searched_n_proteins"] for x in alias_rows),
                  "current_files_ids_six": sum(x["current_file_ids"] for x in alias_rows),
                  "search_summary_mtime": pd.Timestamp(Path(sdir / "summary.txt").stat().st_mtime, unit="s").isoformat(),
                  "source": "searched.chunk*.tsv n_proteins and n_bad_id_prefix; summary.txt 'bad id prefixes'; "
                            "headers of proteins_path files of prefix_aliases.tsv; seqdb/proteins/<sha1(locustag)[:2]>/<locustag>.proteins.fa.gz"}
    # hit rows with an alias prefix (candidates of the full search)
    amap = dict(zip(al.alias_prefix, al.locustag))
    mel = set(pd.read_csv(pc / "reports/melanin/bin/steps.tsv", sep="\t").step)
    cnt = {}
    for f in sorted(glob.glob(str(sdir / "candidates.chunk*.zst"))):
        for l in zread(f).splitlines():
            if l.startswith("#") or l.startswith("protein_id"):
                continue
            p = l.split("\t")
            if p[0][:8] in amap:
                cnt.setdefault((amap[p[0][:8]], p[8]), 0)
                cnt[(amap[p[0][:8]], p[8])] += 1
    byg, bys = {}, {}
    for (g, s), v in cnt.items():
        byg[g] = byg.get(g, 0) + v
        if s in mel:
            bys[s] = bys.get(s, 0) + v
    N["alias_hit_rows"] = {"all_steps_total": sum(cnt.values()), "by_genome": byg, "melanin_by_step": bys,
                           "melanin_total": sum(bys.values()), "genomes_with_melanin_hit_row": sorted({g for (g, s) in cnt if s in mel}),
                           "source": "candidates.chunk*.PROVISIONAL.tsv.zst rows whose protein id prefix is an alias prefix"}
    # candidates not placed (Table 2 runs): candidates - (target + decoy + other + unassigned)
    rows = {}
    for fn, key in (("other_steps_summary.tsv", "v1"), ("other_steps_summary.v2.tsv", "v2"), ("other_steps_summary.allplace.tsv", "allplace")):
        rows[key] = pd.read_csv(pc / "results/step5" / fn, sep="\t").set_index("run")
    runs = {"ayg1": ("v1", "ayg1"), "hppd": ("v2", "hppd_v2"), "tyrosinase": ("allplace", "tyrosinase_v2_allplace")}
    notp = {}
    for s, (key, run) in runs.items():
        r = rows[key].loc[run]
        notp[s] = int(r.candidates - r.call_target - r.call_decoy - r.call_other - r.call_unassigned)
    N["not_placed"] = {"by_step": notp, "total": sum(notp.values()),
                       "source": "step5 other_steps_summary*.tsv: candidates - call_target - call_decoy - call_other - call_unassigned of the runs of Table 2"}

    # ---- per-genome table: route gap, overlaps, Dothideomycetes ---------------------------------------------------------
    g = pd.read_csv(a.calls, sep="\t", na_values="NA", keep_default_na=False)
    s = g[g.searched == 1].copy()
    steps = ["thn_synthase", "hexaketide_pks", "heptaketide_pks", "scytalone_dehydratase", "t3hn_reductase", "ayg1", "t4hn_reductase",
             "tyrosinase", "laccase_abr2", "laccase_diphenol", "mco_abr1"]
    for c in steps:
        s[c] = s[c].astype(int)
    gap = []
    for pks, name in (("thn_synthase", "pks_thn"), ("hexaketide_pks", "pks_hexaketide"), ("heptaketide_pks", "pks_heptaketide")):
        x = s[(s[pks] == 1) & (s.scytalone_dehydratase == 1)]
        gap.append({"route": name, "steps_without_t3hn": f"{pks},scytalone_dehydratase", "genomes_with_those_steps": len(x),
                    "of_which_with_t3hn_reductase": int((x.t3hn_reductase == 1).sum())})
    pd.DataFrame(gap).to_csv(out / "route_gap_placed.tsv", sep="\t", index=False)
    old = {"pks_thn_old_thn_t4hn_scytalone": int(((s.thn_synthase == 1) & (s.t4hn_reductase == 1) & (s.scytalone_dehydratase == 1)).sum()),
           "pks_hexaketide_old_hex_ayg1_t4hn_scytalone": int(((s.hexaketide_pks == 1) & (s.ayg1 == 1) & (s.t4hn_reductase == 1) & (s.scytalone_dehydratase == 1)).sum())}
    t3 = s[s.t3hn_reductase == 1]
    N["route_gap"] = {"rows": gap, "t3hn_genomes": len(t3), "t3hn_sordariomycetes": int((t3.CLASS == "Sordariomycetes").sum()),
                      "d_route_genomes": int(s.D_route.astype(int).sum()), "old_rule_counts": old,
                      "source": "genome_calls.relabel.tsv (build_genome_calls.py + relabel_rules.py); route_gap_placed.tsv"}
    for c in ("laccase_diphenol", "L_route"):
        s[c] = s[c].astype(int)
    N["overlaps"] = {"tyr_and_abr2": int(((s.tyrosinase == 1) & (s.laccase_abr2 == 1)).sum()),
                     "tyr_and_ld": int(((s.tyrosinase == 1) & (s.laccase_diphenol == 1)).sum()),
                     "ld_and_abr2": int(((s.laccase_diphenol == 1) & (s.laccase_abr2 == 1)).sum()),
                     "L_route": int(s.L_route.sum()), "L_route_with_tyrosinase_family": int(((s.L_route == 1) | (s.tyrosinase == 1)).sum()),
                     "source": "genome_calls.relabel.tsv"}
    d = s[s.CLASS == "Dothideomycetes"]
    hp = d[["hit_thn_synthase", "hit_hexaketide_pks", "hit_heptaketide_pks"]].astype(float).sum(axis=1) > 0
    N["dothideomycetes"] = {"genomes": len(d), "thn_hit_row": int((d.hit_thn_synthase.astype(float) == 1).sum()), "any_pks_hit_row": int(hp.sum()),
                            "thn_placed": int((d.thn_synthase == 1).sum()), "any_pks_placed": int((d.D_pks.astype(int) == 1).sum()),
                            "source": "genome_calls.relabel.tsv, CLASS == Dothideomycetes"}
    # ---- steps.tsv roles --------------------------------------------------------------------------------------------------
    st = pd.read_csv(pc / "reports/melanin/bin/steps.tsv", sep="\t")
    N["roles"] = {"placed": list(st[st.role == "placed"].step), "family_present": list(st[st.role == "family_present"].step),
                  "strict_route_placed_steps": 3, "source": "reports/melanin/bin/steps.tsv; relabel_rules.py ROUTES (3 steps per route)"}
    json.dump(N, open(out / "numbers.json", "w"), indent=1)
    print("wrote", out / "numbers.json", "and", out / "route_gap_placed.tsv")


if __name__ == "__main__":
    main()
