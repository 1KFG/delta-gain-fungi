#!/usr/bin/env python3.12
"""Make a chunk manifest (chunk_id, locustag, proteins_path) for a re-search of genomes whose protein file changed.
usage: research_manifest.py <changed.tsv> <prefix_aliases.tsv> <out.tsv>
locustag = prefix of the first protein id of the CURRENT file (search_chunk.py checks that every id starts with locustag_)."""
import csv, gzip, sys
changed, aliases, out = sys.argv[1:4]
alias = {r["locustag"]: r["alias_prefix"] for r in csv.DictReader(open(aliases), delimiter="\t")}
rows = list(csv.DictReader(open(changed), delimiter="\t"))
with open(out, "w") as fo:
    fo.write("chunk_id\tlocustag\tproteins_path\n")
    for r in rows:
        op = gzip.open if r["proteins_path"].endswith(".gz") else open
        with op(r["proteins_path"], "rt") as fh:
            first = fh.readline()
        pref = first[1:].split()[0].split("_")[0]
        note = ""
        if pref != r["locustag"]:
            note = f"prefix_changed {r['locustag']}->{pref}" + (" (in alias table)" if alias.get(r["locustag"]) == pref else " (NOT in alias table)")
            print(r["locustag"], note, file=sys.stderr)
        fo.write(f"0\t{pref}\t{r['proteins_path']}\n")
print(len(rows), "genomes", file=sys.stderr)
