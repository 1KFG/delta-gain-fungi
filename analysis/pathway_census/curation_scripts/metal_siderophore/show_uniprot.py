#!/usr/bin/env python3.12
"""Print the checked fields of UniProt entries (arguments: accessions; FEAT as first argument also prints Region/Domain features)."""
import sys

from h import uniprot

args = sys.argv[1:]
feat = bool(args and args[0] == "FEAT")
if feat:
    args.pop(0)
for acc in args:
    j = uniprot(acc)
    genes = j.get("genes") or [{}]
    g = genes[0].get("geneName", {}).get("value") or ";".join(x["value"] for x in genes[0].get("orfNames", []) + genes[0].get("orderedLocusNames", []))
    pn = j["proteinDescription"].get("recommendedName", {}).get("fullName", {}).get("value", "")
    print(f"## {acc} | {j['entryType'][:17]} | {g} | {j['organism']['scientificName']} | {pn} | {j['sequence']['length']} aa")
    for c in j.get("comments", []):
        if c["commentType"] in ("FUNCTION", "DISRUPTION PHENOTYPE"):
            for t in c.get("texts", []):
                ev = sorted({e.get("evidenceCode", "") + ":" + e.get("id", "") for e in t.get("evidences", [])})
                print(f"   {c['commentType']}: {t['value'][:700]}  [{' '.join(ev)[:200]}]")
        if c["commentType"] == "CATALYTIC ACTIVITY":
            r = c["reaction"]
            ev = sorted({e.get("evidenceCode", "") + ":" + e.get("id", "") for e in r.get("evidences", [])})
            print(f"   CATALYTIC: {r['name'][:200]} EC {r.get('ecNumber','-')} [{' '.join(ev)[:120]}]")
    if feat:
        for f in j.get("features", []):
            if f["type"] in ("Region", "Domain"):
                print(f"   {f['type']}\t{f['location']['start']['value']}-{f['location']['end']['value']}\t{f.get('description','')}")
