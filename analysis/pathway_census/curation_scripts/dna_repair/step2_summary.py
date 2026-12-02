"""Join the step 2 tables of the 8 DNA repair and damage-sensing pathways.

Adapted from curation_scripts/antioxidant_ros/step2_summary.py of the branch pathway-census-ros (same columns, same
rules), for 8 pathway ids. Run from analysis/pathway_census with /usr/bin/python3.12. No BASH_SOURCE; paths are
relative to the working directory.

Outputs:
  results/step2/dna_repair_step2_summary.PROVISIONAL.tsv           one row per active step (91)
  results/step2/dna_repair_all/sibling_cross_scores.PROVISIONAL.tsv  references of sibling steps on each step HMM
Inputs: results/step2/<id>/{step_scores,leave_one_out,min_scores,target_scores_at_min}.PROVISIONAL.tsv,
  results/step2/<id>/diag_undefined/target_scores_dummy0.PROVISIONAL.tsv (steps with no rule value),
  results/step2/dna_repair_all/target_scores_at_min.union.PROVISIONAL.tsv (all 91 HMMs on the references and decoys
  of all 8 pathways; used for sibling steps that sit in different pathway files), refs/<id>/provenance.tsv.

A decoy row whose accession is an own reference of the step is left out (a reference of one step is a decoy of
another by design; bin/score_refs_decoys.py counts such a pair as a decoy of its own step). Those accessions are
named in own_refs_listed_as_decoy. max_decoy_tool is the value of bin/score_refs_decoys.py, which does not
exclude them. Decoys are the decoy rows of the step's own pathway file, as in the tool.
Only ACTIVE steps (the steps of the pathway YAML files; refs/<id>/provenance.tsv) are written. Steps parked after
the run keep their rows in the per-pathway result tables; this script leaves them out, and leaves out target rows
that belong to a parked step. It also writes the combined rule table for the active steps:
  results/step3/dna_repair_all/min_scores.combined.PROVISIONAL.tsv   (one row per active step with a min_score)
Thin margin: the best decoy (own-reference pairs excluded) is at least 0.85 times min_score.
"""
import csv
import glob
import os

PW = ["dna_repair_ber", "dna_repair_ner", "dna_repair_uv_direct", "dna_repair_mmr", "dna_repair_hr",
      "dna_repair_nhej", "dna_repair_tls", "dna_damage_sensing_checkpoint"]
GROUPS = {
    "reca_family": ["rad51", "dmc1", "rad55", "rad57"],
    "muts": ["msh1", "msh2", "msh3", "msh6"],
    "mutl": ["mlh1", "pms2", "mlh2", "mlh3"],
    "y_family_polymerases": ["rev1", "polh", "polk"],
    "rev_set": ["rev1", "rev3", "rev7"],
    "photolyase_cryptochrome": ["cpd_photolyase", "photolyase_64", "cry_dash"],
    "snf2": ["rad16_ggr", "csb", "rad54", "rdh54", "rad5"],
    "pikk_kinases": ["atr", "atm"],
    "checkpoint_kinases": ["chek2", "dun1", "chek1"],
    "hhh_gpd_glycosylases": ["ogg1", "nthl1", "mutyh", "alka"],
    "udg_superfamily": ["ung", "tdg"],
    "rad2_xpg_nucleases": ["fen1", "xpg", "exo1"],
    "atp_ligases": ["lig1", "lig4"],
    "ercc4_nucleases": ["xpf", "mus81"],
    "rad52_family": ["rad52", "rad59"],
    "uvrd_helicases": ["srs2", "fbh1"],
    "ku": ["ku70", "ku80"],
    "alkyltransferase_fold": ["mgmt", "atl"],
    "clamp_9_1_1": ["rad9", "rad1", "hus1"],
    "xrcc4_like": ["xrcc4", "xlf"],
}


def rd(p):
    return list(csv.DictReader(open(p), delimiter="\t")) if os.path.exists(p) else []


def f(x):
    try:
        v = float(x)
    except (TypeError, ValueError):
        return None
    return None if v != v else v


def phylum(lineage, fungal):
    t = [x.strip() for x in lineage.split(">")]
    if fungal != "true":
        return "non-fungal:" + (t[0] if t and t[0] else "Bacteria or other")
    for anchor in ("Dikarya", "Fungi incertae sedis"):
        if anchor in t and t.index(anchor) + 1 < len(t):
            return t[t.index(anchor) + 1]
    return t[1] if len(t) > 1 else "Fungi"


own, spp, phy, pw_of, nfung = {}, {}, {}, {}, {}
for p in PW:
    for r in rd(f"refs/{p}/provenance.tsv"):
        s = r["step_id"]
        pw_of[s] = p
        own.setdefault(s, set()).add(r["accession"])
        spp.setdefault(s, set()).add(" ".join(r["species"].split()[:2]))
        phy.setdefault(s, set()).add(phylum(r["lineage"], r["fungal"]))
        nfung[s] = nfung.get(s, 0) + (r["fungal"] == "true")
ndec = {}
for p in PW:
    for fa in glob.glob(f"refs/{p}/decoys/*.faa"):
        ndec[os.path.basename(fa)[:-4]] = sum(1 for line in open(fa) if line.startswith(">"))

ss, ms, loo, tg = {}, {}, {}, {}
for p in PW:
    d = f"results/step2/{p}/"
    for r in rd(d + "step_scores.PROVISIONAL.tsv"):
        ss[r["step"]] = r
    for r in rd(d + "min_scores.PROVISIONAL.tsv"):
        ms[r["step"]] = r
    for r in rd(d + "leave_one_out.PROVISIONAL.tsv"):
        loo.setdefault(r["step"], []).append(r)
    for r in rd(d + "target_scores_at_min.PROVISIONAL.tsv") + rd(d + "diag_undefined/target_scores_dummy0.PROVISIONAL.tsv"):
        tg.setdefault(r["step"], []).append(r)
union = {}
for r in rd("results/step2/dna_repair_all/target_scores_at_min.union.PROVISIONAL.tsv"):
    union.setdefault(r["step"], []).append(r)

out = []
for s in sorted(pw_of, key=lambda x: (PW.index(pw_of[x]), x)):
    r = ss.get(s, {})
    m = ms.get(s)
    mn = f(m["min_score"]) if m else None
    allt = [x for x in tg.get(s, []) if x["target_step"] in pw_of]
    art = sorted({x["accession"] for x in allt if x["target_kind"] == "decoy" and x["accession"] in own[s]})
    dsc, refsc = {}, {}
    for x in allt:
        if x["target_kind"] == "decoy" and x["accession"] not in own[s]:
            dsc[x["accession"]] = max(dsc.get(x["accession"], 0), float(x["score"]))
        if x["target_kind"] == "ref":
            refsc[x["accession"]] = max(refsc.get(x["accession"], 0), float(x["score"]))
    xfile = {}
    for x in union.get(s, []):  # references of steps of OTHER pathway files
        if x["target_kind"] == "ref" and pw_of.get(x["target_step"]) != pw_of[s] and x["accession"] not in own[s]:
            xfile[x["accession"]] = max(xfile.get(x["accession"], 0), float(x["score"]))
    maxd = max(dsc.values()) if dsc else None
    lo = [(f(x["loo_score"]), x["held_out"]) for x in loo.get(s, [])]
    found = sorted([x for x in lo if x[0] is not None])
    notfound = [a for v, a in lo if v is None]
    dec = {a: v for a, v in dsc.items() if mn is not None and v >= mn}
    oth = {a: v for a, v in refsc.items() if mn is not None and v >= mn}
    xf = {a: v for a, v in xfile.items() if mn is not None and v >= mn and a not in oth}
    if not r:
        basis = "undefined: bin/score_refs_decoys.py failed on this step (mafft refuses a single sequence of this length in the leave-one-out)"
    elif m:
        basis = m["basis"]
    elif int(float(r["n_refs"])) >= 2:
        basis = "undefined: no held-out reference is found by the leave-one-out HMM (no hit at E <= 10)"
    else:
        basis = "undefined: no decoy scores"
    out.append(dict(
        pathway=pw_of[s], step=s, n_refs=len(own[s]), n_fungal_refs=nfung[s], n_species=len(spp[s]),
        phyla=";".join(sorted(phy[s])), n_decoy_rows=ndec.get(s, 0),
        ref_min=r.get("ref_min", ""), ref_max=r.get("ref_max", ""), loo_min=r.get("loo_min", ""),
        loo_min_accession=found[0][1] if found else "", loo_second_lowest=found[1][0] if len(found) > 1 else "",
        loo_not_found=r.get("loo_not_found", ""), loo_not_found_accessions=";".join(notfound),
        max_decoy_tool=r.get("max_decoy_score", ""), max_decoy_excl_own_refs=maxd if maxd is not None else "",
        own_refs_listed_as_decoy=";".join(art), min_score=m["min_score"] if m else "", basis=basis,
        decoy_within_15pct_or_above=("yes" if maxd >= 0.85 * mn else "no") if mn is not None and maxd is not None else "",
        decoys_at_or_above=";".join(f"{a}:{v}" for a, v in sorted(dec.items(), key=lambda kv: -kv[1])),
        other_refs_at_or_above=";".join(f"{a}:{v}" for a, v in sorted(oth.items(), key=lambda kv: -kv[1])),
        other_file_refs_at_or_above=";".join(f"{a}:{v}" for a, v in sorted(xf.items(), key=lambda kv: -kv[1]))))
with open("results/step2/dna_repair_step2_summary.PROVISIONAL.tsv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(out[0]), delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(out)
print(len(out), "steps")

sib = []
for g, steps in GROUPS.items():
    for s in steps:
        if s not in pw_of:
            continue
        mn = f(ms[s]["min_score"]) if s in ms else None
        for t in steps:
            if t == s or t not in pw_of:
                continue
            for acc in sorted(own[t]):
                sc = [float(x["score"]) for x in union.get(s, []) if x["accession"] == acc]
                sc = max(sc) if sc else None
                if mn is None:
                    flag, score = "no min_score for this HMM", ""
                else:
                    flag = "yes" if sc is not None and sc >= mn else "no"
                    score = sc if sc is not None else "no hit E<=10"
                sib.append(dict(group=g, hmm_step=s, hmm_min_score=mn if mn is not None else "", ref_of_step=t,
                                accession=acc, also_own_ref_of_hmm_step="yes" if acc in own[s] else "no",
                                score_on_hmm=score, at_or_above_min=flag))
with open("results/step2/dna_repair_all/sibling_cross_scores.PROVISIONAL.tsv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(sib[0]), delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(sib)
print(len(sib), "sibling rows")

comb = [ms[r["step"]] for r in out if r["step"] in ms]
missing = [r["step"] for r in out if r["step"] not in ms]
os.makedirs("results/step3/dna_repair_all", exist_ok=True)
with open("results/step3/dna_repair_all/min_scores.combined.PROVISIONAL.tsv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(comb[0]), delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(comb)
print(len(comb), "rows in the combined min_scores table; active steps without a min_score:", missing)
