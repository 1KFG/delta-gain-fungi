#!/usr/bin/env python3.12
"""PubMed search (esearch, then esummary titles). Arguments: queries. Paced at 2 requests per second or less."""
import json
import sys
import time
import urllib.parse

from h import get

E = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
for q in sys.argv[1:]:
    j = json.loads(get(E + "esearch.fcgi?db=pubmed&retmode=json&retmax=8&sort=relevance&term=" + urllib.parse.quote(q)))
    ids = j["esearchresult"]["idlist"]
    print(f"## {q}  count={j['esearchresult']['count']}")
    time.sleep(0.5)
    if not ids:
        continue
    s = json.loads(get(E + "esummary.fcgi?db=pubmed&retmode=json&id=" + ",".join(ids)))["result"]
    for i in ids:
        r = s[i]
        print("  ", i, r.get("pubdate", "")[:4], r.get("source", ""), (r.get("sortfirstauthor") or ""), r.get("title", "")[:150], sep=" | ")
    time.sleep(0.5)
