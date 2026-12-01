#!/usr/bin/env python3.12
"""Survey of GO terms, Pfam families and reviewed fungal UniProt entries for the antioxidant / ROS topic.

One-off curation helper (not tested code). Needs network access to www.ebi.ac.uk and rest.uniprot.org.
Nothing is taken from memory: every GO name comes from QuickGO, every Pfam name from the InterPro API,
every count from the `X-Total-Results` header of a UniProt REST search, and every protein row from the
UniProt REST TSV stream.

Outputs (in curation_scripts/antioxidant_ros/survey/):
  go_terms.tsv        GO id, name and aspect from QuickGO, obsolete flag, number of reviewed fungal
                      (taxonomy 4751) UniProtKB entries annotated with the term or a descendant,
                      and the number of rows actually retrieved for it.
  pfam_families.tsv   Pfam id, name from InterPro, number of reviewed fungal entries, number of all
                      reviewed entries.
  reviewed_fungal.tsv.gz  every reviewed fungal entry that carries one or more of the GO terms or Pfam
                      families of the survey (one row per entry; columns `go_hit` and `pfam_hit`
                      list the survey terms that returned it).

Run from analysis/pathway_census:
  /usr/bin/python3.12 curation_scripts/antioxidant_ros/survey.py
"""
import csv
import gzip
import io
import json
import time
import urllib.parse
import urllib.request
from datetime import date
from pathlib import Path

HERE = Path(__file__).resolve().parent
OUT = HERE / "survey"
UA = {"User-Agent": "pathway-census-curation"}
FUNGI = "4751"

# GO ids to check. The names are NOT written here; they are fetched from QuickGO.
GO_IDS = [
    "GO:0004784", "GO:0004096", "GO:0004601", "GO:0004602", "GO:0051920", "GO:0015035",
    "GO:0004791", "GO:0004362", "GO:0004364", "GO:0006979", "GO:0034599", "GO:0098869",
    # added by the curator; each is checked the same way
    "GO:0008113", "GO:0033743", "GO:0004130", "GO:0009916", "GO:0016175", "GO:0008941",
    "GO:0004357", "GO:0004363", "GO:0032542", "GO:0003885", "GO:0016532", "GO:0008379",
    "GO:0052699", "GO:0047066", "GO:0033744", "GO:0016209", "GO:0006801", "GO:0042744",
    "GO:0006749", "GO:0045454", "GO:0008785", "GO:0050136", "GO:0015038", "GO:0033745", "GO:0016176",
]

# Pfam ids to check. Names are fetched from InterPro.
PFAM_IDS = [
    "PF00080", "PF00081", "PF02777", "PF09055", "PF00403",            # SOD, CCS
    "PF00199", "PF06628", "PF18011", "PF00141",                       # catalase, haem peroxidase
    "PF00255", "PF00578", "PF10417", "PF08534", "PF02195",            # GPX, Prx, Srx
    "PF00085", "PF07992", "PF02852", "PF00462",                       # Trx, TrxR/GR, Grx
    "PF03074", "PF03917", "PF03199", "PF02955", "PF02951",            # GSH1, GSH2
    "PF02798", "PF00043", "PF13409", "PF13410", "PF13417", "PF14497", "PF01124",  # GST
    "PF01625", "PF01641", "PF13185", "PF01590",                       # Msr
    "PF01786",                                                        # AOX
    "PF00042", "PF00970", "PF00175",                                  # flavohaemoglobin
    "PF01794", "PF08022", "PF08030",                                  # NOX / ferric reductase
    "PF01565", "PF04030",                                             # ALO
    "PF12867", "PF03781", "PF10017",                                  # Egt1
    "PF02566",                                                        # OsmC/Ohr
    "PF01126",                                                        # haem oxygenase (not used; checked)
    "PF00564", "PF00515", "PF13181",                                  # NoxR (PB1, TPR)
    "PF00248", "PF00266",                                             # ARA2 and Egt2 families (not used; checked)
]

FIELDS = ("accession,id,reviewed,gene_names,organism_name,organism_id,protein_name,length,ec,"
          "xref_pfam,xref_interpro,xref_panther,go_id,lit_pubmed_id,annotation_score,protein_existence,"
          "cc_subcellular_location")


def get(url, want_headers=False):
    last = None
    for i in range(4):
        try:
            req = urllib.request.Request(url, headers={**UA, "Accept": "application/json"}
                                         if "QuickGO" in url else UA)
            with urllib.request.urlopen(req, timeout=120) as r:
                body = r.read()
                return (body, r.headers) if want_headers else body
        except Exception as e:  # noqa: BLE001
            last = e
            time.sleep(15 * (i + 1))
    raise RuntimeError(f"{url}: {last}")


def total(query):
    url = ("https://rest.uniprot.org/uniprotkb/search?size=1&format=tsv&fields=accession&query="
           + urllib.parse.quote(query))
    _, h = get(url, want_headers=True)
    return int(h["X-Total-Results"])


def stream(query):
    url = ("https://rest.uniprot.org/uniprotkb/stream?format=tsv&fields=" + FIELDS + "&query="
           + urllib.parse.quote(query))
    txt = get(url).decode()
    return list(csv.DictReader(io.StringIO(txt), delimiter="\t"))


def main():
    OUT.mkdir(exist_ok=True)
    today = date.today().isoformat()
    rows: dict[str, dict] = {}

    # GO terms
    go_rows = []
    for chunk in (GO_IDS[i:i + 20] for i in range(0, len(GO_IDS), 20)):
        d = json.loads(get("https://www.ebi.ac.uk/QuickGO/services/ontology/go/terms/" + ",".join(chunk)))
        found = {r["id"]: r for r in d["results"]}
        for g in chunk:
            r = found.get(g)
            if r is None:
                go_rows.append({"go_id": g, "name": "NOT FOUND IN QUICKGO", "aspect": "", "obsolete": "",
                                "n_reviewed_fungal": "", "n_retrieved": "", "retrieved_on": today})
                continue
            q = f"reviewed:true AND taxonomy_id:{FUNGI} AND go:{g.split(':')[1]}"
            n = total(q)
            got = stream(q)
            for x in got:
                e = rows.setdefault(x["Entry"], {**x, "go_hit": set(), "pfam_hit": set()})
                e["go_hit"].add(g)
            go_rows.append({"go_id": g, "name": r["name"], "aspect": r["aspect"],
                            "obsolete": str(r["isObsolete"]).lower(), "n_reviewed_fungal": n,
                            "n_retrieved": len(got), "retrieved_on": today})
            print(g, r["name"], n, len(got), flush=True)
    with open(OUT / "go_terms.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(go_rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(go_rows)

    # Pfam families
    pf_rows = []
    for p in PFAM_IDS:
        try:
            d = json.loads(get(f"https://www.ebi.ac.uk/interpro/api/entry/pfam/{p}"))
            m = d["metadata"]
            name = m["name"]["name"] if isinstance(m["name"], dict) else m["name"]
            short = m["name"].get("short", "") if isinstance(m["name"], dict) else ""
        except Exception as e:  # noqa: BLE001
            name, short = f"NOT FOUND IN INTERPRO ({e})", ""
        q = f"reviewed:true AND taxonomy_id:{FUNGI} AND xref:pfam-{p}"
        n = total(q)
        n_all = total(f"reviewed:true AND xref:pfam-{p}")
        got = stream(q)
        for x in got:
            e = rows.setdefault(x["Entry"], {**x, "go_hit": set(), "pfam_hit": set()})
            e["pfam_hit"].add(p)
        pf_rows.append({"pfam_id": p, "short_name": short, "name": name, "n_reviewed_fungal": n,
                        "n_retrieved": len(got), "n_reviewed_all": n_all, "retrieved_on": today})
        print(p, short, name, n, len(got), n_all, flush=True)
    with open(OUT / "pfam_families.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(pf_rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(pf_rows)

    cols = [c for c in next(iter(rows.values())) if c not in ("go_hit", "pfam_hit")] + ["go_hit", "pfam_hit"]
    with gzip.open(OUT / "reviewed_fungal.tsv.gz", "wt", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", lineterminator="\n")
        w.writeheader()
        for acc in sorted(rows):
            r = dict(rows[acc])
            r["go_hit"] = ";".join(sorted(r["go_hit"]))
            r["pfam_hit"] = ";".join(sorted(r["pfam_hit"]))
            w.writerow(r)
    print("entries", len(rows))


if __name__ == "__main__":
    main()
