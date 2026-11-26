#!/usr/bin/env python3.12
"""Verify GO terms by name in QuickGO and count reviewed fungal UniProtKB entries per term.

One-off curation helper (not tested code). Needs network access to www.ebi.ac.uk and rest.uniprot.org.
The curator gives term NAMES only. The id of each term comes from the QuickGO search (exact name
match, case-insensitive). A name with no exact match is written with an empty id and the three best
QuickGO suggestions, so that no id is ever taken from memory.
Outputs (in this directory):
  go_terms.tsv        name asked, id, QuickGO name, aspect, obsolete, evidence_root, n reviewed fungal
                      entries (UniProt query `go:<id> AND taxonomy_id:4751 AND reviewed:true`; UniProt
                      documents that the `go` field also matches descendant terms), same count for
                      all fungal entries, retrieval date.
  go_descendants.tsv  root id, descendant id, descendant name (QuickGO, relations is_a and part_of),
                      for the terms with evidence_root = yes. build.py uses this set to decide which
                      GO annotations of a protein count as DNA repair or DNA damage evidence.
Run: /usr/bin/python3.12 curation_scripts/dna_repair/go_terms.py
"""
import csv, json, time, urllib.parse, urllib.request
from datetime import date
from pathlib import Path

HERE = Path(__file__).resolve().parent
UA = {"User-Agent": "pathway-census-curation", "Accept": "application/json"}

# (term name as asked, use as evidence root?)
TERMS = [
    ("DNA repair", True),
    ("DNA damage response", True),
    ("cellular response to DNA damage stimulus", False),   # the name in the task text; kept to record the result
    ("base-excision repair", False),
    ("nucleotide-excision repair", False),
    ("mismatch repair", False),
    ("double-strand break repair", False),
    ("double-strand break repair via homologous recombination", False),
    ("double-strand break repair via nonhomologous end joining", False),
    ("recombinational repair", False),
    ("translesion synthesis", True),
    ("error-prone translesion synthesis", False),
    ("postreplication repair", False),                     # name in the task text
    ("DNA damage tolerance", True),
    ("photoreactive repair", False),
    ("UV-damage excision repair", False),
    ("DNA alkylation repair", False),
    ("interstrand cross-link repair", False),
    ("single strand break repair", False),
    ("mitochondrial DNA repair", False),
    ("DNA integrity checkpoint signaling", True),
    ("DNA damage checkpoint signaling", False),
    ("mitotic DNA damage checkpoint signaling", False),
    ("DNA replication checkpoint signaling", False),
    ("signal transduction in response to DNA damage", False),
    ("double-strand break repair sensing", False),         # name in the owner's instruction
    ("cellular response to UV", True),
    ("DNA recombination", True),
    ("damaged DNA binding", True),
    ("DNA damage sensor activity", True),
    ("mismatched DNA binding", True),
    ("DNA N-glycosylase activity", True),
    ("DNA-(apurinic or apyrimidinic site) endonuclease activity", True),
    ("DNA photolyase activity", True),
    ("deoxyribodipyrimidine photo-lyase activity", False),
    ("DNA (6-4) photolyase activity", False),
    ("methylated-DNA-[protein]-cysteine S-methyltransferase activity", True),
    ("DNA helicase activity", True),
    ("DNA nuclease activity", True),
    ("DNA ligase activity", True),
    ("DNA-directed DNA polymerase activity", True),
    ("single-stranded DNA binding", True),
    ("NAD+ poly-ADP-ribosyltransferase activity", True),
]


def get(url, want_headers=False):
    err = None
    for attempt in range(7):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=90) as r:
                body = r.read().decode()
                time.sleep(0.6)  # stay under the UniProt rate limit (HTTP 429 seen at a faster pace)
                return (body, r.headers) if want_headers else body
        except Exception as e:  # noqa: BLE001
            err = e
            time.sleep(5 + 10 * attempt)
    raise SystemExit(f"fetch failed: {url}: {err}")


def quickgo_exact(name):
    url = ("https://www.ebi.ac.uk/QuickGO/services/ontology/go/search?limit=10&query="
           + urllib.parse.quote(name))
    res = json.loads(get(url))["results"]
    hit = [r for r in res if r["name"].lower() == name.lower()]
    return (hit[0] if hit else None), [f"{r['id']} {r['name']}" for r in res[:3]]


def uniprot_count(goid, reviewed):
    q = f"(go:{goid.split(':')[1]}) AND (taxonomy_id:4751)" + (" AND (reviewed:true)" if reviewed else "")
    url = "https://rest.uniprot.org/uniprotkb/search?size=1&fields=accession&format=tsv&query=" + urllib.parse.quote(q)
    _, headers = get(url, want_headers=True)
    return headers.get("x-total-results", "")


def descendants(goid):
    url = ("https://www.ebi.ac.uk/QuickGO/services/ontology/go/terms/" + urllib.parse.quote(goid)
           + "/descendants?relations=is_a%2Cpart_of")
    res = json.loads(get(url))["results"][0]
    return res.get("descendants", [])


def term_names(ids):
    out = {}
    ids = sorted(ids)
    for i in range(0, len(ids), 100):
        chunk = ids[i:i + 100]
        url = "https://www.ebi.ac.uk/QuickGO/services/ontology/go/terms/" + urllib.parse.quote(",".join(chunk))
        for r in json.loads(get(url))["results"]:
            out[r["id"]] = r["name"]
        time.sleep(0.2)
    return out


def main():
    today = date.today().isoformat()
    rows, roots = [], []
    for name, root in TERMS:
        hit, sugg = quickgo_exact(name)
        if hit is None:
            rows.append([name, "", "NO EXACT NAME IN QUICKGO; suggestions: " + " | ".join(sugg), "", "", "no", "", "", today])
            continue
        n_rev = uniprot_count(hit["id"], True)
        n_all = uniprot_count(hit["id"], False)
        rows.append([name, hit["id"], hit["name"], hit["aspect"], str(hit["isObsolete"]).lower(),
                     "yes" if root else "no", n_rev, n_all, today])
        if root:
            roots.append(hit["id"])
        time.sleep(0.2)
    with open(HERE / "go_terms.tsv", "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["name_asked", "go_id", "quickgo_name", "aspect", "obsolete", "evidence_root",
                    "n_reviewed_fungal_uniprot", "n_all_fungal_uniprot", "retrieved_on"])
        w.writerows(rows)
    desc = {r: descendants(r) for r in roots}
    names = term_names({d for v in desc.values() for d in v} | set(roots))
    with open(HERE / "go_descendants.tsv", "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["root_id", "go_id", "name"])
        for r in roots:
            w.writerow([r, r, names.get(r, "")])
            for d in sorted(desc[r]):
                w.writerow([r, d, names.get(d, "")])
    print(f"{len(rows)} terms, {sum(1 for r in rows if r[1])} with an exact QuickGO name, "
          f"{len(roots)} roots, {len({d for v in desc.values() for d in v} | set(roots))} ids in the evidence set")


if __name__ == "__main__":
    main()
