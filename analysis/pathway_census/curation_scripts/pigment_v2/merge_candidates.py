#!/usr/bin/env python3.12
"""Replace the candidate rows of re-searched genomes (2026-11-28).
usage: merge_candidates.py --old <search dir> --new <re-search dir> --changed <changed.tsv> --aliases <prefix_aliases.tsv> --steps s1,s2 --out <dir> --report <tsv>
Old rows whose protein id prefix is the locustag (or the alias prefix) of a re-searched genome are dropped from every old chunk file of the steps in --steps;
the new rows (steps in --steps) are written as chunk00006. searched.chunk*.tsv: old rows of re-searched genomes removed, new rows added as chunk00006.
Rows of other steps in the old files are kept unchanged (none expected). The report has per step: old rows, dropped rows, new rows, merged rows, and per genome old/new row counts."""
import argparse, csv, glob, io, os, subprocess, sys
from collections import Counter

ap = argparse.ArgumentParser()
ap.add_argument("--old", required=True); ap.add_argument("--new", required=True); ap.add_argument("--changed", required=True)
ap.add_argument("--aliases", required=True); ap.add_argument("--steps", required=True); ap.add_argument("--out", required=True); ap.add_argument("--report", required=True)
a = ap.parse_args()
steps = set(a.steps.split(","))
alias = {r["locustag"]: r["alias_prefix"] for r in csv.DictReader(open(a.aliases), delimiter="\t")}
chg = [r["locustag"] for r in csv.DictReader(open(a.changed), delimiter="\t")]
drop = set(chg) | {alias[l] for l in chg if l in alias}
os.makedirs(a.out, exist_ok=True)

def zread(p):
    return subprocess.run(["zstd", "-dc", p], check=True, capture_output=True).stdout.decode().splitlines()
def zwrite(p, lines):
    subprocess.run(["zstd", "-q", "-T0", "-f", "-o", p], input=("\n".join(lines) + "\n").encode(), check=True)

pref = lambda pid: pid.split("_")[0]
old_cnt = Counter(); new_cnt = Counter(); dropped = Counter(); kept = Counter(); old_total = Counter()
header = None
for p in sorted(glob.glob(f"{a.old}/candidates.chunk*.PROVISIONAL.tsv.zst")):
    lines = zread(p)
    out = [l for l in lines if l.startswith("#")]
    hdr = [l for l in lines if not l.startswith("#")][0]; header = header or hdr
    out.append(hdr)
    for l in lines:
        if l.startswith("#") or l == hdr: continue
        f = l.split("\t"); st = f[-1]
        if st in steps:
            old_total[st] += 1
            if pref(f[0]) in drop:
                dropped[st] += 1; old_cnt[(st, pref(f[0]))] += 1; continue
            kept[st] += 1
        out.append(l)
    zwrite(f"{a.out}/{os.path.basename(p)}", out)
newrows = []
for p in sorted(glob.glob(f"{a.new}/candidates.chunk*.PROVISIONAL.tsv.zst")):
    lines = zread(p)
    hdr = [l for l in lines if not l.startswith("#")][0]
    assert hdr == header, (hdr, header)
    for l in lines:
        if l.startswith("#") or l == hdr: continue
        f = l.split("\t")
        if f[-1] in steps:
            newrows.append(l); new_cnt[(f[-1], pref(f[0]))] += 1
            assert pref(f[0]) in drop, f"new row for a genome not in the changed list: {f[0]}"
zwrite(f"{a.out}/candidates.chunk00006.PROVISIONAL.tsv.zst", ["# PROVISIONAL", header] + newrows)
# searched manifests
ndrop = 0
for p in sorted(glob.glob(f"{a.old}/searched.chunk*.tsv")):
    lines = open(p).read().splitlines()
    cm = [l for l in lines if l.startswith("#")]; body = [l for l in lines if not l.startswith("#")]
    out = cm + [body[0]] + [l for l in body[1:] if l.split("\t")[0] not in drop and l.split("\t")[0] not in set(chg)]
    ndrop += len(body) - 1 - (len(out) - len(cm) - 1)
    open(f"{a.out}/{os.path.basename(p)}", "w").write("\n".join(out) + "\n")
nl = open(glob.glob(f"{a.new}/searched.chunk*.tsv")[0]).read().splitlines()
open(f"{a.out}/searched.chunk00006.tsv", "w").write("\n".join(nl) + "\n")
with open(a.report, "w") as fo:
    fo.write("step\told_rows\tdropped_rows\tkept_rows\tnew_rows\tmerged_rows\n")
    for s in sorted(steps):
        n = sum(v for (st, _), v in new_cnt.items() if st == s)
        fo.write(f"{s}\t{old_total[s]}\t{dropped[s]}\t{kept[s]}\t{n}\t{kept[s]+n}\n")
    fo.write("\n#genome_prefix\tstep\told_rows\tnew_rows\n")
    keys = sorted(set(old_cnt) | set(new_cnt))
    for (st, pf) in keys:
        fo.write(f"{pf}\t{st}\t{old_cnt[(st,pf)]}\t{new_cnt[(st,pf)]}\n")
print("searched rows removed:", ndrop, file=sys.stderr)
