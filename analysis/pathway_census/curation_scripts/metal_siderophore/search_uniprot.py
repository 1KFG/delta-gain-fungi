#!/usr/bin/env python3.12
"""Print UniProt search rows (arguments: queries). Used to find candidate references and decoys.
Run: /usr/bin/python3.12 search_uniprot.py '<query>' ...   (add LIMIT=n as first argument to cap rows, default 12)"""
import sys

from h import uniprot_search

FIELDS = "accession,reviewed,gene_primary,organism_name,protein_name,length,xref_pfam,annotation_score"
args = sys.argv[1:]
lim = 12
if args and args[0].startswith("LIMIT="):
    lim = int(args.pop(0)[6:])
for q in args:
    lines, total = uniprot_search(q, FIELDS, size=min(lim, 500)) if False else (None, None)
    import urllib.parse
    from h import get
    body, hdr = get("https://rest.uniprot.org/uniprotkb/search?format=tsv&size=%d&fields=%s&query=%s"
                    % (lim, FIELDS, urllib.parse.quote(q)), headers=True, accept="text/plain")
    print(f"## {q}  total={hdr.get('x-total-results')}")
    for ln in body.splitlines()[1:]:
        c = ln.split("\t")
        print("  ", c[0], c[1][:3], c[2], c[3][:40], c[4][:60], c[5], c[6], c[7], sep="|")
