#!/usr/bin/env python3.12
"""Open-access full text from Europe PMC with a word search. Arguments: PMCID, words. Prints the sentences that hold a word.
Prints NO FULL TEXT when Europe PMC has none."""
import re
import sys

from h import cached

pmc, words = sys.argv[1], sys.argv[2:]
try:
    xml = cached(f"{pmc}.xml", f"https://www.ebi.ac.uk/europepmc/webservices/rest/{pmc}/fullTextXML", accept="application/xml")
except RuntimeError:
    sys.exit("NO FULL TEXT")
text = re.sub(r"<[^>]+>", " ", xml)
text = re.sub(r"\s+", " ", text)
for s in re.split(r"(?<=[.!?]) ", text):
    if any(w in s for w in words):
        print("-", s[:600])
