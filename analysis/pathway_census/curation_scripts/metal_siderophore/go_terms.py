#!/usr/bin/env python3.12
"""GO terms of the metal / siderophore topic: check each id in QuickGO, count reviewed fungal UniProt entries.

One-off build helper. Needs network access (QuickGO, rest.uniprot.org).
Writes refs/metal_topic/go_terms.tsv (one row per GO id: name, aspect, obsolete flag from QuickGO,
count of reviewed UniProtKB entries in Fungi, taxon 4751) and refs/metal_topic/go_reviewed_fungal.tsv
(one row per (GO id, entry) actually retrieved). The UniProt `go:` search includes the descendant terms.
Run from analysis/pathway_census: /usr/bin/python3.12 curation_scripts/metal_siderophore/go_terms.py
"""
import json
import time
from datetime import date

from h import REFS, get, uniprot_search

# Ids come from QuickGO name searches made on 2026-11-26; this script re-checks each id and name.
# The second block (from GO:0046686) was added after the owner widened the topic to all metals.
GO_IDS = """GO:0019290 GO:0019539 GO:0019540 GO:0031169 GO:0031172 GO:0015891 GO:0044718 GO:0015343 GO:0015344
GO:0033214 GO:0033215 GO:0000293 GO:0052851 GO:0004322 GO:0033573 GO:0015092 GO:0061840 GO:0005381 GO:0006826
GO:0006879 GO:0140315 GO:1990461 GO:0008199 GO:0046938 GO:0016756 GO:0071995 GO:0055070 GO:0006878 GO:0015677
GO:0006825 GO:0016531 GO:0016532 GO:0010273 GO:1990880 GO:0006882 GO:0005385 GO:0000006 GO:0000007 GO:0022883
GO:0140486 GO:0140487 GO:0030026
GO:0046686 GO:1990170 GO:0071276 GO:0015691 GO:0046870 GO:0071585 GO:0098849 GO:0070574 GO:0015086
GO:0046685 GO:0071243 GO:0071722 GO:0015700 GO:0008490 GO:0015105 GO:0030791 GO:0030611 GO:0008794 GO:1903840
GO:0046689 GO:0071288 GO:0015694 GO:0050787 GO:0010288 GO:0071284 GO:0015692 GO:0015094
GO:0010045 GO:0071289 GO:0015675 GO:0035444 GO:0015099 GO:0016151 GO:0035785
GO:0006824 GO:0006877 GO:0010299 GO:0032025 GO:0006828 GO:0071421 GO:0055071
GO:0046687 GO:0071247 GO:0015703 GO:0015109 GO:0010272 GO:0071292 GO:0015673
GO:0030001 GO:0000041 GO:0071248 GO:0010038 GO:0097501 GO:0016530
GO:0046688 GO:1990169 GO:0071280 GO:0010043 GO:1990359 GO:0071294 GO:0034224 GO:0035874 GO:0006799""".split()
FIELDS = "accession,reviewed,gene_primary,organism_name,protein_name,length,xref_pfam"


def main():
    today = date.today().isoformat()
    terms, rows = [], []
    for i in range(0, len(GO_IDS), 20):
        j = json.loads(get("https://www.ebi.ac.uk/QuickGO/services/ontology/go/terms/" + ",".join(GO_IDS[i:i + 20]).replace(":", "%3A")))
        terms += j["results"]
    by = {t["id"]: t for t in terms}
    with open(REFS / "go_terms.tsv", "w") as ft, open(REFS / "go_reviewed_fungal.tsv", "w") as fe:
        ft.write("go_id\tname\taspect\tobsolete\tn_reviewed_fungal_uniprot\tquery\tretrieved_on\n")
        fe.write("go_id\t" + FIELDS.replace(",", "\t") + "\n")
        for g in GO_IDS:
            t = by.get(g)
            if t is None:
                ft.write(f"{g}\tNOT FOUND IN QUICKGO\t\t\t\t\t{today}\n")
                continue
            q = f"(go:{g[3:]}) AND (taxonomy_id:4751) AND (reviewed:true)"
            lines, total = uniprot_search(q, FIELDS)
            assert total == len(lines) - 1, (g, total, len(lines))
            ft.write(f"{g}\t{t['name']}\t{t['aspect']}\t{str(t['isObsolete']).lower()}\t{total}\t{q}\t{today}\n")
            for ln in lines[1:]:
                fe.write(g + "\t" + ln + "\n")
            print(g, t["name"], total, sep="\t", flush=True)
            time.sleep(0.2)


if __name__ == "__main__":
    main()
