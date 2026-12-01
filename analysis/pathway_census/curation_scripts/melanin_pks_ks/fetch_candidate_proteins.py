#!/usr/bin/env python3.12
"""Write the full-length sequences of the candidate proteins from the SEARCH protein files (the proteins_path column of
searched.chunk*.tsv of the search folder), not from seqdb.
Usage: fetch_candidate_proteins.py ids.txt SEARCH_DIR out.faa out_missing.tsv [workers]
ids.txt: one protein id per line (the locustag is the part before the first underscore)."""
import glob, gzip, csv, sys
from concurrent.futures import ThreadPoolExecutor
from collections import defaultdict
ids_f, sdir, out, miss = sys.argv[1:5]
workers = int(sys.argv[5]) if len(sys.argv) > 5 else 4
ids = [l.strip() for l in open(ids_f) if l.strip()]
by_tag = defaultdict(set)
for i in ids:
    by_tag[i.split("_")[0]].add(i)
path = {}
for f in sorted(glob.glob(f"{sdir}/searched.chunk*.tsv")):
    with open(f) as fh:
        rows = [l for l in fh if not l.startswith("#")]
    for r in csv.DictReader(rows, delimiter="\t"):
        path[r["locustag"]] = r["proteins_path"]
def get(tag):
    p = path.get(tag)
    if p is None:
        return tag, {}, "tag_not_in_searched_manifests"
    want, got, name, buf = by_tag[tag], {}, None, []
    try:
        op = gzip.open if p.endswith(".gz") else open
        with op(p, "rt") as fh:
            for line in fh:
                if line.startswith(">"):
                    if name in want: got[name] = "".join(buf)
                    name, buf = line[1:].split()[0], []
                else:
                    buf.append(line.strip())
            if name in want: got[name] = "".join(buf)
    except OSError as e:
        return tag, got, f"read_error:{type(e).__name__}"
    return tag, got, ""
n = 0; fails = []
with ThreadPoolExecutor(workers) as ex, open(out, "w") as fo:
    for tag, got, err in ex.map(get, sorted(by_tag)):
        for i in sorted(by_tag[tag]):
            if i in got:
                fo.write(f">{i}\n{got[i]}\n"); n += 1
            else:
                fails.append((i, err or "id_not_in_protein_file"))
with open(miss, "w") as fm:
    fm.write("protein_id\treason\n")
    for i, w in fails: fm.write(f"{i}\t{w}\n")
print(f"wrote {n} of {len(ids)}; missing {len(fails)}", file=sys.stderr)
