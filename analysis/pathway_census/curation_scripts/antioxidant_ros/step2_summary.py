"""Join the step 2 tables of antioxidant_ros into results/step2/antioxidant_ros_step2_summary.PROVISIONAL.tsv and the
sibling cross-score table results/step2/antioxidant_ros/sibling_cross_scores.PROVISIONAL.tsv.
Run from analysis/pathway_census with /usr/bin/python3.12. No BASH_SOURCE; paths relative to the working directory.

A decoy row whose accession is an own reference of the step is left out (a reference of one step is a decoy of
another by design; bin/score_refs_decoys.py counts such a pair as a decoy of its own step). Those accessions are named in
own_refs_listed_as_decoy. max_decoy_tool is the value of bin/score_refs_decoys.py, which does not exclude them.
Reference species and phylum come from refs/antioxidant_ros/reference_details.tsv."""
import csv

P = "antioxidant_ros"
D = f"results/step2/{P}/"
GROUPS = {
    "cuzn_fold": ["sod_cuzn", "sod_cu_only"],
    "catalase_core": ["cat_small", "cat_large_l1", "cat_large_l2"],
    "peroxiredoxin": ["prx_typical_2cys", "prx_1cys", "prx_q", "prx5"],
    "nox": ["nox_a", "nox_b"],
    "extra_katg_ccp": ["katg", "ccp"],
    "extra_trr_glr": ["trr", "glr"],
    "extra_grx": ["grx_dithiol", "grx_monothiol"],
}


def rd(p):
    return list(csv.DictReader(open(p), delimiter="\t"))


def f(x):
    return float(x) if x not in ("", None) else None


ss = {r["step"]: r for r in rd(D + "step_scores.PROVISIONAL.tsv")}
ms = {r["step"]: r for r in rd(D + "min_scores.PROVISIONAL.tsv")}
tg = rd(D + "target_scores_at_min.PROVISIONAL.tsv")
det = rd(f"refs/{P}/reference_details.tsv")
own, spp, phy = {}, {}, {}
for r in det:
    own.setdefault(r["step_id"], set()).add(r["accession"])
    spp.setdefault(r["step_id"], set()).add(r["species"].split(" (")[0])
    phy.setdefault(r["step_id"], set()).add(r["phylum"])
ndec = {}
import glob, os
for fa in glob.glob(f"refs/{P}/decoys/*.faa"):
    ndec[os.path.basename(fa)[:-4]] = sum(1 for l in open(fa) if l.startswith(">"))

out = []
for s, r in sorted(ss.items()):
    m = ms.get(s)
    mn = f(m["min_score"]) if m else None
    allt = [x for x in tg if x["step"] == s]
    art = sorted({x["accession"] for x in allt if x["target_kind"] == "decoy" and x["accession"] in own[s]})
    dsc = {}
    for x in allt:
        if x["target_kind"] == "decoy" and x["accession"] not in own[s]:
            dsc[x["accession"]] = max(dsc.get(x["accession"], 0), float(x["score"]))
    maxd = max(dsc.values()) if dsc else None
    refsc = {}
    for x in allt:
        if x["target_kind"] == "ref":
            refsc[x["accession"]] = max(refsc.get(x["accession"], 0), float(x["score"]))
    dec = {a: v for a, v in dsc.items() if mn is not None and v >= mn}
    oth = {a: v for a, v in refsc.items() if mn is not None and v >= mn}
    thin = ""
    if mn is not None and maxd is not None:
        thin = "yes" if maxd >= 0.85 * mn else "no"
    out.append(dict(
        step=s, n_refs=r["n_refs"], n_species=len(spp[s]), phyla=";".join(sorted(phy[s])), n_decoy_rows=ndec.get(s, 0),
        ref_min=r["ref_min"], ref_max=r["ref_max"], loo_min=r["loo_min"], loo_not_found=r["loo_not_found"],
        max_decoy_tool=r["max_decoy_score"], max_decoy_excl_own_refs=maxd if maxd is not None else "",
        own_refs_listed_as_decoy=";".join(art), min_score=m["min_score"] if m else "",
        basis=m["basis"] if m else "undefined: no decoy scores (decoys have no hit at E <= 10)",
        decoy_within_15pct_or_above=thin,
        decoys_at_or_above=";".join(f"{a}:{v}" for a, v in sorted(dec.items(), key=lambda kv: -kv[1])),
        other_refs_at_or_above=";".join(f"{a}:{v}" for a, v in sorted(oth.items(), key=lambda kv: -kv[1]))))
with open("results/step2/antioxidant_ros_step2_summary.PROVISIONAL.tsv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(out[0]), delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(out)
print(len(out), "steps")

# sibling cross-scores: every reference of a sibling step, scored on the HMM of each step of the group
refstep = {}
for r in det:
    refstep[r["accession"]] = r["step_id"]
sib = []
for g, steps in GROUPS.items():
    for s in steps:
        mn = f(ms[s]["min_score"])
        for t in steps:
            if t == s:
                continue
            for acc in sorted(own[t]):
                sc = [float(x["score"]) for x in tg if x["step"] == s and x["accession"] == acc]
                sc = max(sc) if sc else None
                sib.append(dict(group=g, hmm_step=s, hmm_min_score=mn, ref_of_step=t, accession=acc,
                                score_on_hmm=sc if sc is not None else "no hit E<=10",
                                at_or_above_min="yes" if sc is not None and sc >= mn else "no"))
with open(D + "sibling_cross_scores.PROVISIONAL.tsv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(sib[0]), delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(sib)
print(len(sib), "sibling rows")
