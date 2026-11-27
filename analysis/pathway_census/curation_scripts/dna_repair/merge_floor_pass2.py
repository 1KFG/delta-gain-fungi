#!/usr/bin/python3.12
"""Merge floor-pass-2 rows (xpb >= 100, rad16_ggr >= 250) into a NEW candidate set (PROVISIONAL).

Input : results/search/dna_repair_full/candidates.chunk*.PROVISIONAL.tsv.zst (pass 1, untouched)
        results/search/dna_repair_floor_pass2/candidates.chunk*.PROVISIONAL.tsv.zst (pass 2, untouched)
        results/step3/dna_repair_all/min_scores.combined.PROVISIONAL.tsv (rule table, floors)
Output: results/search/dna_repair_merged_v2/ : 24 chunk files with the layout of pass 1 (a genome stays in its pass 1 chunk, so that
        a protein is in one chunk file only). Pass 1 rows of xpb and rad16_ggr are removed; pass 2 rows of xpb and rad16_ggr at the owner
        floor are added to the chunk of their genome. blm: pass 1 rows only (unchanged floor).
Every kept row is checked against the floor of the rule table. Reads and writes zstd through the zstd command.
"""
import csv, glob, hashlib, io, json, os, subprocess, sys
ROOT = sys.argv[1]
full = sorted(glob.glob(f"{ROOT}/results/search/dna_repair_full/candidates.chunk*.PROVISIONAL.tsv.zst"))
p2 = sorted(glob.glob(f"{ROOT}/results/search/dna_repair_floor_pass2/candidates.chunk*.PROVISIONAL.tsv.zst"))
out = f"{ROOT}/results/search/dna_repair_merged_v2"
os.makedirs(out, exist_ok=True)
floor = {}
for r in csv.DictReader(open(f"{ROOT}/results/step3/dna_repair_all/min_scores.combined.PROVISIONAL.tsv"), delimiter="\t"):
    floor[r["step"] if "step" in r else list(r.values())[0]] = float(r["min_score"])
NEW = {"xpb", "rad16_ggr"}
counts = {}; dropped = {}; added = {}; below = 0
def writer(path):
    return subprocess.Popen(["zstd", "-q", "-f", "-T0", "-o", path], stdin=subprocess.PIPE, text=True)
def reader(path):
    return subprocess.Popen(["zstdcat", path], stdout=subprocess.PIPE, text=True).stdout
# genome -> pass 1 chunk
chunk_of = {}
for i, p in enumerate(full):
    for ln in open(p.replace("candidates.chunk", "searched.chunk").replace(".PROVISIONAL.tsv.zst", ".tsv")):
        if ln.startswith("#") or ln.startswith("locustag"): continue
        chunk_of[ln.split("\t")[0]] = i
alias = {}
for ln in open(f"{ROOT}/results/manifests/prefix_aliases.6rows.tsv"):
    f = ln.rstrip("\n").split("\t")
    if f[0] != "locustag": alias[f[1]] = f[0]
extra = {i: [] for i in range(len(full))}; hdr = None
for p in p2:
    for line in reader(p):
        if line.startswith("#") or line.startswith("protein_id"):
            if line.startswith("protein_id"): hdr = line
            continue
        f = line.rstrip("\n").split("\t"); step = f[8]
        if step not in NEW: continue
        if float(f[2]) < floor[step] - 1e-9:
            below += 1; continue
        pre = f[0].rsplit("_", 1)[0]; pre = alias.get(pre, pre)
        extra[chunk_of[pre]].append(line); added[step] = added.get(step, 0) + 1
for i, p in enumerate(full):
    w = writer(f"{out}/candidates.chunk{i:05d}.PROVISIONAL.tsv.zst")
    for line in reader(p):
        if line.startswith("#") or line.startswith("protein_id"):
            w.stdin.write(line); continue
        f = line.rstrip("\n").split("\t"); step = f[8]; sc = float(f[2])
        if step in NEW:
            dropped[step] = dropped.get(step, 0) + 1; continue
        if sc < floor[step] - 1e-9:
            below += 1; continue
        counts[step] = counts.get(step, 0) + 1
        w.stdin.write(line)
    for line in extra[i]:
        k = line.rstrip("\n").split("\t")[8]; counts[k] = counts.get(k, 0) + 1
        w.stdin.write(line)
    w.stdin.close(); w.wait()
tot = sum(counts.values())
with open(f"{out}/rows_per_step.tsv", "w") as fo:
    fo.write("step\tfloor\trows\n")
    for s in sorted(counts): fo.write(f"{s}\t{floor[s]}\t{counts[s]}\n")
summ = dict(chunks=len(full), rows=tot, steps=len(counts), rows_dropped_pass1=dropped, rows_added_pass2=added, rows_below_floor_skipped=below)
json.dump(summ, open(f"{out}/merge_summary.json", "w"), indent=1)
print(json.dumps(summ))
