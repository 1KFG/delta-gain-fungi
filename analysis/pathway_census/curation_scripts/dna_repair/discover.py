#!/usr/bin/env python3.12
"""Discovery helper for the DNA repair and DNA damage sensing candidate set (2026-11-26).

One-off curation helper (not tested code). Needs network access to rest.uniprot.org.
It lists reviewed fungal UniProtKB entries for a set of gene names or free-text queries, so that
the curator can choose references and decoys by accession. It writes nothing into refs/.
The choices are frozen in catalogue.py; build.py fetches every chosen accession again.

Usage: /usr/bin/python3.12 discover.py genes NAME [NAME ...]      (gene_exact, Fungi, reviewed)
       /usr/bin/python3.12 discover.py query 'UNIPROT QUERY'      (free query, any taxon)
"""
import sys, time, urllib.parse, urllib.request

UA = {"User-Agent": "pathway-census-curation"}
FIELDS = "accession,reviewed,organism_name,organism_id,gene_names,protein_name,length,annotation_score"


def search(query, size=500):
    url = ("https://rest.uniprot.org/uniprotkb/search?format=tsv&size=%d&fields=%s&query=%s"
           % (size, FIELDS, urllib.parse.quote(query)))
    for attempt in range(4):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=60) as r:
                total = r.headers.get("x-total-results")
                return total, r.read().decode().splitlines()[1:]
        except Exception as e:  # noqa: BLE001
            err = e
            time.sleep(2 + 2 * attempt)
    raise SystemExit(f"UniProt search failed for {query!r}: {err}")


def main():
    mode, args = sys.argv[1], sys.argv[2:]
    if mode == "genes":
        for g in args:
            q = f"(gene_exact:{g}) AND (taxonomy_id:4751) AND (reviewed:true)"
            total, rows = search(q)
            print(f"## {g}\ttotal={total}")
            for row in rows:
                print(g + "\t" + row)
            time.sleep(0.2)
    elif mode == "query":
        for q in args:
            total, rows = search(q)
            print(f"## {q}\ttotal={total}")
            for row in rows:
                print(row)
    else:
        raise SystemExit(__doc__)


if __name__ == "__main__":
    main()
