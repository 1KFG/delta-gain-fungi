"""Join the step 2 tables of the six metal pathways into results/step2/metal_step2_summary.PROVISIONAL.tsv.
Run from analysis/pathway_census with /usr/bin/python3.12. Decoys whose accession is an own reference of the step
(a reference of one step is a decoy of another by design) are left out of max_decoy_excl_own_refs and of the decoy list;
they are named in own_refs_listed_as_decoy_elsewhere. max_decoy_tool is the value of bin/score_refs_decoys.py, which does not exclude them."""
import csv, glob, os, sys
rows = []
P = "siderophore_iron copper zinc manganese_nickel_cobalt heavy_metal_detox metallothionein".split()
def rd(p): return list(csv.DictReader(open(p), delimiter="\t"))
def f(x): return float(x) if x not in ("", None) else None
out = []
for p in P:
    d = f"results/step2/{p}/"
    ss = {r["step"]: r for r in rd(d + "step_scores.PROVISIONAL.tsv")}
    ms = {r["step"]: r for r in rd(d + "min_scores.PROVISIONAL.tsv")}
    tg = rd(d + "target_scores_at_min.PROVISIONAL.tsv")
    loo = rd(d + "leave_one_out.PROVISIONAL.tsv")
    own = {}
    for r in rd(f"refs/{p}/provenance.tsv"): own.setdefault(r["step_id"], set()).add(r["accession"])
    for s, r in sorted(ss.items()):
        m = ms.get(s)
        mn = f(m["min_scores"]) if False else (f(m["min_score"]) if m else None)
        allt = [x for x in tg if x["step"] == s and not (x["target_kind"] == "decoy" and x["accession"] in own.get(s, ()))]
        ownasdecoy = sorted({x["accession"] for x in tg if x["step"] == s and x["target_kind"] == "decoy" and x["accession"] in own.get(s, ())})
        dsc = [float(x["score"]) for x in allt if x["target_kind"] == "decoy"]
        maxd2 = max(dsc) if dsc else None
        t = [x for x in allt if x["at_or_above_min"] == "True"] if m else []
        dec = sorted({(x["accession"]) for x in t if x["target_kind"] == "decoy"})
        oth = sorted({(x["accession"]) for x in t if x["target_kind"] == "ref"})
        tops = {}
        for x in t: tops[x["accession"]] = max(tops.get(x["accession"], 0), float(x["score"]))
        out.append(dict(pathway=p, step=s, n_refs=r["n_refs"], ref_min=r["ref_min"], ref_max=r["ref_max"], loo_min=r["loo_min"], loo_not_found=r["loo_not_found"],
                        max_decoy_tool=r["max_decoy_score"], max_decoy_excl_own_refs=maxd2 if maxd2 is not None else "", own_refs_listed_as_decoy_elsewhere=";".join(ownasdecoy), min_score=m["min_score"] if m else "", basis=m["basis"] if m else "undefined: no decoy scores",
                        decoys_at_or_above=";".join(f"{a}:{tops[a]}" for a in dec), other_refs_at_or_above=";".join(f"{a}:{tops[a]}" for a in oth)))
with open("results/step2/metal_step2_summary.PROVISIONAL.tsv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(out[0]), delimiter="\t", lineterminator="\n"); w.writeheader(); w.writerows(out)
print(len(out))
