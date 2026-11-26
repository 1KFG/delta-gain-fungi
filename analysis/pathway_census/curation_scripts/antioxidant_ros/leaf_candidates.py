#!/usr/bin/env python3.12
"""Candidate named TREE LEAVES from phyla that the references do not cover (owner decision Q8, 2026-11-26).

One-off curation helper (not tested code). Needs network access to rest.uniprot.org. Run after build.py.
It builds no tree and fetches no sequence. It writes a table of candidates for a person to check.

Owner rule: an unreviewed orthologue from Basidiomycota, Mucoromycota or Chytridiomycota may be a named
tree leaf. It is never a reference and never enters a score floor. At most one per phylum per step.
Each is flagged in a table with accession, taxon and why it was chosen.

Selection rule of this script (MECHANICAL; the subfamily of a candidate is NOT checked):
  for each active step and each of the three phyla that has no reference in the step,
  search UniProtKB for unreviewed, non-fragment entries of the phylum that carry every Pfam id of the
  step's leaf query (LEAF_PFAM below, default: all ids of `domains_any`) and whose length is between
  0.8 x the shortest and 1.25 x the longest reference of the step. First with the step EC number
  (when the step has a complete one); if that gives nothing, without it. Take the first entry when
  sorted by UniProt annotation score (highest first), then by accession.
A Pfam family can hold several steps (for example PF00080 holds sod_cuzn and sod_cu_only), so a
candidate is a family member of the right size, not a proven member of the step. The column
`same_accession_in_steps` lists the steps that got the same protein.

Output: refs/antioxidant_ros/candidate_tree_leaves.tsv

Run from analysis/pathway_census:
  /usr/bin/python3.12 curation_scripts/antioxidant_ros/leaf_candidates.py
"""
import csv
import io
import json
import sys
import time
import urllib.parse
import urllib.request
from collections import defaultdict
from datetime import date
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(HERE))
import plan  # noqa: E402

UA = {"User-Agent": "pathway-census-curation"}
REFS = ROOT / "refs" / "antioxidant_ros"
# NCBI taxonomy ids; the names are checked against the UniProt taxonomy API before use.
PHYLA = {"Basidiomycota": "5204", "Mucoromycota": "1913637", "Chytridiomycota": "4761"}
# Steps whose leaf query is not "all ids of domains_any" (domains_any is any-of).
LEAF_PFAM = {
    "ccs": ["PF00403"],                 # UniProt lists PF00080 for 1 of the 6 references only
    "cat_large_l1": ["PF00199", "PF06628"],
    "cat_large_l2": ["PF00199", "PF06628"],
    "prx_q": ["PF00578"],
    "egt1": ["PF10017", "PF03781"],
    "yhb1": ["PF00042", "PF00970"],
    "gst_family": ["PF00043"],
    "alo1": ["PF04030", "PF01565"],
}
FIELDS = "accession,organism_name,gene_names,protein_name,length,annotation_score,xref_pfam,ec,protein_existence"


def get(url):
    last = None
    for i in range(6):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=120) as r:
                return r.read().decode(), r.headers
        except Exception as e:  # noqa: BLE001
            last = e
            time.sleep(15 * (i + 1))
    raise RuntimeError(f"{url}: {last}")


def search(query):
    url = ("https://rest.uniprot.org/uniprotkb/search?size=1&format=tsv&sort=annotation_score%20desc&fields="
           + FIELDS + "&query=" + urllib.parse.quote(query))
    txt, h = get(url)
    rows = list(csv.DictReader(io.StringIO(txt), delimiter="\t"))
    time.sleep(1.0)
    return int(h["X-Total-Results"]), (rows[0] if rows else None)


def main():
    for name, tid in PHYLA.items():
        d = json.loads(get(f"https://rest.uniprot.org/taxonomy/{tid}")[0])
        if d["scientificName"] != name:
            raise SystemExit(f"taxonomy {tid} is {d['scientificName']}, not {name}")
    det = list(csv.DictReader(open(REFS / "reference_details.tsv"), delimiter="\t"))
    summ = {r["step_id"]: r for r in csv.DictReader(open(REFS / "step_summary.tsv"), delimiter="\t")}
    ref_acc = {r["accession"] for r in det}
    out = []
    for s in plan.STEPS:
        sid = s["id"]
        if sid in plan.PARKED:
            continue
        have = {r["phylum"] for r in det if r["step_id"] == sid}
        pf = LEAF_PFAM.get(sid, s["domains_any"])
        lo = int(0.8 * int(summ[sid]["ref_length_min"]))
        hi = int(1.25 * int(summ[sid]["ref_length_max"]) + 0.999)
        ec = s["ec"] if s["ec"] and "-" not in s["ec"] else None
        for name, tid in PHYLA.items():
            row = dict(step_id=sid, phylum=name, status="", accession="", organism="", gene_names="", protein_name="",
                       length="", annotation_score="", pfam="", ec_on_entry="", n_matching_entries="",
                       query="", why_chosen="", same_accession_in_steps="", retrieved_on=date.today().isoformat())
            if name in have:
                row["status"] = "not needed: the step has a reference from this phylum"
                out.append(row)
                continue
            base = (f"taxonomy_id:{tid} AND reviewed:false AND fragment:false AND length:[{lo} TO {hi}] AND "
                    + " AND ".join(f"xref:pfam-{p}" for p in pf))
            used, n, hit = "", 0, None
            if ec:
                used = base + f" AND ec:{ec}"
                n, hit = search(used)
            with_ec = bool(hit)
            if not hit:
                used = base
                n, hit = search(used)
            row["query"], row["n_matching_entries"] = used, n
            if not hit:
                row["status"] = "no candidate found by the rule"
            elif hit["Entry"] in ref_acc:
                row["status"] = "no candidate: the first entry is a reference of the set"
            else:
                row.update(status="candidate (subfamily NOT checked)", accession=hit["Entry"], organism=hit["Organism"],
                           gene_names=hit["Gene Names"], protein_name=hit["Protein names"], length=hit["Length"],
                           annotation_score=hit["Annotation"], pfam=hit["Pfam"], ec_on_entry=hit["EC number"],
                           why_chosen=(f"first of {n} unreviewed non-fragment {name} entries with Pfam {'+'.join(pf)}, "
                                       f"length {lo}-{hi}" + (f" and EC {ec}" if with_ec else
                                                               (" (no entry with the step EC)" if ec else ""))
                                       + ", by annotation score"))
            out.append(row)
            print(sid, name, row["status"], row["accession"], row["organism"][:40], flush=True)
    steps_of = defaultdict(list)
    for r in out:
        if r["accession"]:
            steps_of[r["accession"]].append(r["step_id"])
    for r in out:
        if r["accession"] and len(steps_of[r["accession"]]) > 1:
            r["same_accession_in_steps"] = ";".join(steps_of[r["accession"]])
    with open(REFS / "candidate_tree_leaves.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(out[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(out)


if __name__ == "__main__":
    main()
