"""Shared fetch helpers for the metal / siderophore curation (one-off build helpers, not tested code)."""
import json
import time
import urllib.parse
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]          # analysis/pathway_census
REFS = ROOT / "refs" / "metal_topic"   # topic tables (GO terms, counts); not a pathway
CACHE = ROOT / ".cache" / "metal_siderophore"       # git-ignored
UA = {"User-Agent": "pathway-census-curation", "Accept": "application/json"}


def get(url, headers=False, accept=None):
    """GET with six tries and a longer wait after HTTP 429. Returns the body, or (body, response headers)."""
    h = dict(UA)
    if accept:
        h["Accept"] = accept
    err = None
    for i in range(6):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers=h), timeout=90) as r:
                body = r.read().decode()
                return (body, r.headers) if headers else body
        except Exception as e:  # noqa: BLE001
            err = e
            time.sleep(30 if "429" in str(e) else 2 * (i + 1))
    raise RuntimeError(f"{url}: {err}")


def cached(name, url, accept=None):
    """Fetch once and keep the body in the cache directory."""
    CACHE.mkdir(parents=True, exist_ok=True)
    p = CACHE / name
    if p.exists():
        return p.read_text()
    body = get(url, accept=accept)
    p.write_text(body)
    time.sleep(0.6)
    return body


def uniprot(acc):
    return json.loads(cached(f"{acc}.json", f"https://rest.uniprot.org/uniprotkb/{acc}.json"))


def uniprot_search(query, fields, size=500):
    """All rows of a UniProt search as TSV text, plus the total from the response header."""
    url = ("https://rest.uniprot.org/uniprotkb/search?format=tsv&size=%d&fields=%s&query=%s"
           % (size, fields, urllib.parse.quote(query)))
    out, total = [], None
    while url:
        body, hdr = get(url, headers=True, accept="text/plain")
        total = hdr.get("x-total-results", total)
        lines = body.splitlines()
        out += lines if not out else lines[1:]
        link = hdr.get("Link") or ""
        url = link[link.find("<") + 1:link.find(">")] if 'rel="next"' in link else None
        time.sleep(0.3)
    return out, int(total) if total is not None else None


def pubmed_titles(pmids):
    """PMID -> (title, journal, year) from NCBI esummary. A PMID absent from PubMed is absent here."""
    out = {}
    pmids = sorted(set(pmids))
    for i in range(0, len(pmids), 150):
        chunk = pmids[i:i + 150]
        key = "esummary_" + "_".join([chunk[0], chunk[-1], str(len(chunk))]) + ".json"
        j = json.loads(cached(key, "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=pubmed"
                                   "&retmode=json&id=" + ",".join(chunk)))
        for uid, rec in j.get("result", {}).items():
            if uid == "uids" or "error" in rec:
                continue
            out[uid] = (rec.get("title", ""), rec.get("source", ""), rec.get("pubdate", "")[:4])
        time.sleep(0.4)
    return out
