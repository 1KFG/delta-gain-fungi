"""Rule input for make_min_scores.py with the reference-as-decoy artefact removed for single-reference steps.

Why: for a step with one reference the owner rule takes the highest decoy score as the floor.
bin/score_refs_decoys.py counts a protein that is a reference of step A and a decoy of step B as a decoy when it
scores the HMM of step A. For a single-reference step whose reference is a decoy of a sibling step, the tool column
max_decoy_score is then the score of the step's own reference, and the floor would equal the own score.
This script does not change a tool and applies no override. It writes, per pathway,
  results/step2/<id>/step_scores.artefact_excluded.PROVISIONAL.tsv
which is step_scores.PROVISIONAL.tsv with two changes: (1) for each single-reference step, max_decoy_score is the
highest score of a decoy row whose accession is NOT a reference of the step (from target_scores_at_min, which lists
every non-own target with a hit); (2) rows with no rule value are left out (make_min_scores.py stops on them).
It prints every changed value. Then run bin/make_min_scores.py (no option) on the written table.
Run from analysis/pathway_census with /usr/bin/python3.12. No BASH_SOURCE.
"""
import csv
import math
import os

PW = ["dna_repair_ber", "dna_repair_ner", "dna_repair_uv_direct", "dna_repair_mmr", "dna_repair_hr",
      "dna_repair_nhej", "dna_repair_tls", "dna_damage_sensing_checkpoint"]


def num(x):
    try:
        v = float(x)
    except (TypeError, ValueError):
        return None
    return None if math.isnan(v) else v


for p in PW:
    d = f"results/step2/{p}/"
    rows = list(csv.DictReader(open(d + "step_scores.PROVISIONAL.tsv"), delimiter="\t"))
    own = {}
    for r in csv.DictReader(open(f"refs/{p}/provenance.tsv"), delimiter="\t"):
        own.setdefault(r["step_id"], set()).add(r["accession"])
    tg = list(csv.DictReader(open(d + "target_scores_at_min.PROVISIONAL.tsv"), delimiter="\t"))
    keep = []
    for r in rows:
        n = int(float(r["n_refs"]))
        if n == 1:
            sc = [float(x["score"]) for x in tg if x["step"] == r["step"] and x["target_kind"] == "decoy"
                  and x["accession"] not in own[r["step"]]]
            new = max(sc) if sc else None
            print(f"{p}\t{r['step']}\ttool max_decoy_score {r['max_decoy_score']}\texcluding own reference: {new}")
            r = dict(r, max_decoy_score="" if new is None else new)
        v = num(r["loo_min"]) if n >= 2 else num(r["max_decoy_score"])
        if v is None:
            print(f"{p}\t{r['step']}\tno rule value: left out")
            continue
        keep.append(r)
    with open(d + "step_scores.artefact_excluded.PROVISIONAL.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(keep)
