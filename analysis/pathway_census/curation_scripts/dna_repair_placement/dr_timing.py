#!/usr/bin/python3.12
"""Per-tree sizes and timings (PROVISIONAL). Run from analysis/pathway_census. Input: a sacct -P dump (JobID,JobName,State,Elapsed,MaxRSS,AllocCPUS) given as argv[1].
Output: results/step5/dna_repair/tree_timing.PROVISIONAL.tsv"""
import json, os, re, sys
R = "results/step5/" + os.environ.get("DR_RESDIR", "dna_repair")
name, el, rss = {}, {}, {}
for l in open(sys.argv[1]):
    r = l.rstrip("\n").split("|")
    if r[0].endswith(".batch"): rss[r[0][:-6]] = r[4]
    else: name[r[0]] = r[1]; el[r[0]] = r[3]
trees = [l.split("\t")[0] for l in open("curation_scripts/dna_repair_placement/trees.tsv")][1:]
with open(f"{R}/tree_timing.PROVISIONAL.tsv", "w") as fo:
    fo.write("tree\tproteins\tdomains\textract_failures\tclusters_0.5\treps\tleaves\ttrim_columns\ttrim_gap_pct\tlogL\tprepare_seconds\tplace_elapsed\tplace_maxrss\tboot_seconds_per_task_min_max\n")
    for t in trees:
        d = f"{R}/{t}"; seqs = n = g = 0
        for l in open(f"{d}/ref_set.trim.afa"):
            if l[0] == ">": seqs += 1
            else: n += len(l.strip()); g += l.count("-")
        ex = json.load(open(f"{d}/extract_summary.json")); rs = json.load(open(f"{d}/reps_summary.json"))
        tm = open(f"{d}/prepare_timing.txt").read().split(); tot = int(tm[tm.index("total") + 1])
        ll = re.search(r"Final LogLikelihood: (\S+)", open(f"{d}/raxml.log").read())
        pj = open(f"{d}/.place_job").read().strip()
        bt = [int(re.search(r"seconds (\d+)", open(f"{d}/bootstrap_nni/{f}").read()).group(1)) for f in os.listdir(f"{d}/bootstrap_nni") if f.endswith(".time")]
        fo.write("\t".join(map(str, [t, ex["rows_in_step"], ex["domains_extracted"], ex["failures"], rs["clusters"], rs["representatives_selected"], seqs, n // seqs,
                 f"{100*g/n:.1f}", ll.group(1) if ll else "", tot, el.get(pj, ""), rss.get(pj, ""), f"{min(bt)}-{max(bt)}"])) + "\n")
