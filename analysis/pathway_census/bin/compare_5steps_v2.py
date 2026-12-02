#!/usr/bin/env python3
"""Compare the five-step carotenoid gain/loss re-run (carotenoid_noMicro_blasto_5steps_v2) with the earlier five-step run.

Usage: compare_5steps_v2.py --old <old gainloss dir> --new <new gainloss dir> [--old-null <dir> --new-null <dir>] --out-prefix <path prefix>
Writes <prefix>.calls_diff.tsv, <prefix>.counts_compare.tsv, <prefix>.co_events_compare.tsv, <prefix>.edge_events_compare.tsv,
<prefix>.null_compare.tsv (when null dirs are given) and prints a summary. Plain TSV input.
"""
import argparse, csv


def rd(p, key=None):
    rows = list(csv.DictReader(open(p), delimiter="\t"))
    return rows if key is None else {tuple(r[k] for k in key): r for r in rows}


def f4(x):
    try:
        return f"{float(x):.4g}"
    except ValueError:
        return x


def wr(p, hdr, rows):
    with open(p, "w") as fh:
        fh.write("\t".join(hdr) + "\n")
        for r in rows:
            fh.write("\t".join(str(x) for x in r) + "\n")


def main():
    ap = argparse.ArgumentParser()
    for k in ("old", "new", "out-prefix"):
        ap.add_argument("--" + k, required=True)
    ap.add_argument("--old-null"); ap.add_argument("--new-null")
    a = ap.parse_args()
    # calls
    co = rd(a.old + "/calls.tsv", ["locustag"]); cn = rd(a.new + "/calls.tsv", ["locustag"])
    steps = [c for c in next(iter(cn.values())) if c.endswith("_source") is False and c not in
             ("locustag", "PHYLUM", "SUBPHYLUM", "CLASS", "ORDER", "FAMILY", "GENUS", "searched", "dropped_phylum")]
    diff = []
    for k in co:
        for s in steps:
            if co[k][s] != cn[k][s]:
                diff.append([k[0], co[k]["PHYLUM"], co[k]["CLASS"], co[k]["GENUS"], s, co[k][s], cn[k][s]])
    wr(a.out_prefix + ".calls_diff.tsv", ["locustag", "phylum", "class", "genus", "step", "old", "new"], diff)
    print("tips:", len(co), len(cn), "same set:", set(co) == set(cn), "| calls that differ:", len(diff), [(d[0], d[3], d[4], d[5] + ">" + d[6]) for d in diff])
    # counts
    go = rd(a.old + "/gainloss_counts.tsv", ["root", "step", "model"]); gn = rd(a.new + "/gainloss_counts.tsv", ["root", "step", "model"])
    ints = ["n_tips", "n_present", "n_absent", "npar", "gains", "losses", "uncertain", "same", "n_edges", "pars_changes", "pars_gains_late",
            "pars_losses_late", "pars_gains_early", "pars_losses_early", "best_by_AIC"]
    flo = ["logLik", "AIC", "rate_01", "rate_10", "delta_AIC_ARD_minus_ER"]
    rows, ndiff = [], 0
    for k in go:
        o, n = go[k], gn[k]
        d = [c for c in ints if o[c] != n[c]]
        ndiff += bool(d)
        rows.append(list(k) + [";".join(d) or "-"] + [f"{o[c]}>{n[c]}" for c in ["n_present", "n_absent", "gains", "losses", "uncertain", "best_by_AIC"]] +
                    [f"{float(o[c]):.6g}>{float(n[c]):.6g}" for c in ["AIC", "rate_01", "rate_10", "delta_AIC_ARD_minus_ER"]])
    wr(a.out_prefix + ".counts_compare.tsv", ["root", "step", "model", "int_cols_differ", "n_present", "n_absent", "gains", "losses", "uncertain",
       "best_by_AIC", "AIC", "rate_01", "rate_10", "delta_AIC_ARD_minus_ER"], rows)
    print("gainloss_counts rows:", len(go), "rows with a differing integer column:", ndiff)
    for r in rows:
        if r[3] != "-":
            print("  differs:", r[:3], r[3], r[4:10])
    # co events
    eo = rd(a.old + "/co_events.tsv", ["root", "step_a", "step_b", "event_a", "event_b"]); en = rd(a.new + "/co_events.tsv", ["root", "step_a", "step_b", "event_a", "event_b"])
    rows = []
    for k in eo:
        o, n = eo[k], en[k]
        rows.append(list(k) + [o["observed"] + ">" + n["observed"], f4(o['expected']) + ">" + f4(n['expected']), f4(o['p']) + ">" + f4(n['p']),
                    f4(o['q']) + ">" + f4(n['q']), int(o["observed"] != n["observed"])])
    wr(a.out_prefix + ".co_events_compare.tsv", ["root", "step_a", "step_b", "event_a", "event_b", "observed", "expected", "p", "q", "observed_differs"], rows)
    print("co_events rows:", len(eo), "keys equal:", set(eo) == set(en), "| observed differs in", sum(r[-1] for r in rows), "rows; q differs in",
          sum(eo[k]["q"] != en[k]["q"] for k in eo), "rows; p differs in", sum(eo[k]["p"] != en[k]["p"] for k in eo))
    # edge events
    ao = rd(a.old + "/edge_events_primary.tsv", ["edge"]); an = rd(a.new + "/edge_events_primary.tsv", ["edge"])
    rows = []
    for k in ao:
        for s in steps:
            c = s + "_event"
            if ao[k][c] != an[k][c]:
                rows.append([k[0], an[k]["parent"], an[k]["child"], an[k]["n_tips"], an[k]["top_label"], s, ao[k][c], an[k][c]])
    wr(a.out_prefix + ".edge_events_compare.tsv", ["edge", "parent", "child", "n_tips", "top_label", "step", "old", "new"], rows)
    print("edges:", len(ao), len(an), "| edge event calls that differ:", len(rows), [(r[0], r[3], r[5], r[6] + ">" + r[7]) for r in rows][:40])
    # null
    if a.old_null and a.new_null:
        no = rd(a.old_null + "/null_summary.tsv", ["variant", "step_a", "step_b", "type", "scope"]); nn = rd(a.new_null + "/null_summary.tsv", ["variant", "step_a", "step_b", "type", "scope"])
        rows = []
        for k in no:
            if k[0] != "stationary_match0.1" or k not in nn:
                continue
            o, n = no[k], nn[k]
            rows.append(list(k[1:]) + [o["observed"] + ">" + n["observed"], f4(o['null_mean']) + ">" + f4(n['null_mean']),
                        f4(o['p']) + ">" + f4(n['p']), f4(o['q']) + ">" + f4(n['q']), int(o["p"] != n["p"])])
        wr(a.out_prefix + ".null_compare.tsv", ["step_a", "step_b", "type", "scope", "observed", "null_mean", "p", "q", "p_differs"], rows)
        print("null (matched) rows:", len(rows), "p differs in", sum(r[-1] for r in rows))


main()
