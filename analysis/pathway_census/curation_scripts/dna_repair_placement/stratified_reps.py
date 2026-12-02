#!/usr/bin/env python3.12
"""Step-stratified draw of representatives for a joint tree (ros_metal placement run; PROPOSED).

Why: the default draw of step5_place.py `select-reps` is stratified by phylum only. For NOX and ferric reductase the 248,134 domains form
5,563 clusters at 0.5 identity; 47 of them have a NOX representative. A draw of 300 would give about 3 of them.
Rule: the cap is shared over the steps (best step of the cluster representative) by water-filling: a step with fewer clusters than its
share takes all of them, the rest goes to the other steps in equal parts. Inside a step the draw is the select-reps draw
(stratified by phylum, seed 1) on the clusters of that step only.
Usage: stratified_reps.py --clusters clusters.tsv.zst --scores scores.tsv --genomes genomes.tsv.zst --max-reps 300 --out-ids rep_ids.txt \
  --out-json reps_summary.json --out-report reps_by_phylum.tsv --step5-place /path/bin/step5_place.py
Run from analysis/pathway_census with /usr/bin/python3.12 and zstd on PATH."""
import argparse, collections, csv, json, subprocess, sys, tempfile
from pathlib import Path

ap = argparse.ArgumentParser()
ap.add_argument("--clusters", required=True)
ap.add_argument("--scores", required=True)
ap.add_argument("--genomes", required=True)
ap.add_argument("--max-reps", type=int, default=300)
ap.add_argument("--out-ids", required=True)
ap.add_argument("--out-json", required=True)
ap.add_argument("--out-report", required=True)
ap.add_argument("--step5-place", required=True)
a = ap.parse_args()

best = {r["protein_id"]: r["best_step"] for r in csv.DictReader(open(a.scores), delimiter="\t")}
if a.clusters.endswith(".zst"):
    lines = subprocess.run(["zstd", "-dc", a.clusters], capture_output=True, check=True).stdout.decode().splitlines()
else:
    lines = open(a.clusters).read().splitlines()
by_rep = collections.defaultdict(list)
for l in lines:
    r, m = l.split("\t")[:2]
    by_rep[r].append(l)
steps = collections.defaultdict(list)
for rep in by_rep:
    steps[best[rep]].append(rep)
# water-filling
alloc, left, todo = {}, a.max_reps, sorted(steps, key=lambda s: len(steps[s]))
while todo:
    share = left // len(todo)
    s = todo[0]
    if len(steps[s]) <= share:
        alloc[s] = len(steps[s]); left -= alloc[s]; todo.pop(0)
    else:
        for s in todo:
            alloc[s] = share
        break
tmp = Path(tempfile.mkdtemp(dir="."))
ids, rows, summary = [], [], {"clusters_by_step": {s: len(v) for s, v in steps.items()}, "allocation": alloc, "max_reps": a.max_reps}
for s, reps in sorted(steps.items()):
    cf = tmp / f"clusters.{s}.tsv"
    cf.write_text("".join(l + "\n" for r in reps for l in by_rep[r]))
    oi, orp, oj = tmp / f"ids.{s}.txt", tmp / f"rep.{s}.tsv", tmp / f"sum.{s}.json"
    subprocess.run([sys.executable, a.step5_place, "select-reps", "--clusters", str(cf), "--genomes", a.genomes,
                    "--max-reps", str(alloc[s]), "--seed", "1", "--out-ids", str(oi), "--out-report", str(orp),
                    "--out-json", str(oj)], check=True, stdout=subprocess.DEVNULL)
    ids += [l.strip() for l in open(oi) if l.strip()]
    summary[f"selected_{s}"] = len([l for l in open(oi) if l.strip()])
Path(a.out_ids).write_text("".join(i + "\n" for i in ids))
summary.update({"representatives_total": sum(len(v) for v in steps.values()), "representatives_selected": len(ids),
                "clusters": len(by_rep), "capped": len(ids) < len(by_rep), "rule": "step-stratified water-filling, phylum-stratified inside"})
Path(a.out_json).write_text(json.dumps(summary, indent=1))
# phylum report of the whole set, via the default tool on all clusters (report only)
subprocess.run([sys.executable, a.step5_place, "select-reps", "--clusters", a.clusters, "--genomes", a.genomes,
                "--max-reps", "100000", "--seed", "1", "--out-ids", str(tmp / "all_ids.txt"), "--out-report", a.out_report,
                "--out-json", str(tmp / "all.json")], check=True, stdout=subprocess.DEVNULL)
for f in tmp.iterdir():
    f.unlink()
tmp.rmdir()
print(json.dumps(summary))
