#!/usr/bin/env python3
"""Summarise and check the full BFD search for the antioxidant_ros and metal pathways (64 steps).

Usage: ros_metal_step4_summary.py <search_dir> <manifests_dir> <step_pathway.tsv> <min_scores.tsv> <aliases.tsv> <out_dir> [projection.tsv]
Reads candidates.chunk*.zst and searched.chunk*.tsv. Writes small tables to <out_dir>.
The full-search check (same as the melanin/mycosporine run, plus the alias fix):
  - every chunk wrote a searched file; union equals the has_proteins genomes of genomes.tsv.zst
  - no genome searched twice; all status `searched`
  - bad id prefixes: allowed only for the genomes in the alias file, and only if the prefix of every candidate
    maps to a locustag or an alias prefix of the table.
Python 3.12 stdlib only. zstd is read by shelling out to `zstd -dc`.
"""
import csv, subprocess, sys, glob, os, collections, statistics


def zlines(path):
    p = subprocess.Popen(["zstd", "-dc", path], stdout=subprocess.PIPE, text=True)
    yield from p.stdout
    p.wait()


def main():
    sdir, mdir, sp, ms, ali, odir = sys.argv[1:7]
    proj = {}
    if len(sys.argv) > 7:
        for r in csv.DictReader(open(sys.argv[7]), delimiter="\t"):
            proj[r["step"]] = float(r["projected_rows"])
    os.makedirs(odir, exist_ok=True)
    step_path = {r["step"]: r["pathway"] for r in csv.DictReader(open(sp), delimiter="\t")}
    min_score = {r["step"]: float(r["min_score"]) for r in csv.DictReader(open(ms), delimiter="\t")}
    assert set(step_path) == set(min_score), "step ids differ between step_pathway and min_scores"
    alias = {r["locustag"]: r["alias_prefix"] for r in csv.DictReader(open(ali), delimiter="\t")}
    ok = True

    seen = collections.Counter()
    nprot = nbad = 0
    status = collections.Counter()
    per_chunk = {}
    bad_by_genome = {}
    prot_by_genome = {}
    for f in sorted(glob.glob(os.path.join(sdir, "searched.chunk*.tsv"))):
        n = 0
        for line in open(f):
            if line.startswith("#") or line.startswith("locustag"):
                continue
            c = line.rstrip("\n").split("\t")
            seen[c[0]] += 1
            status[c[2]] += 1
            nprot += int(c[3])
            nbad += int(c[4])
            prot_by_genome[c[0]] = int(c[3])
            if int(c[4]):
                bad_by_genome[c[0]] = int(c[4])
            n += 1
        per_chunk[os.path.basename(f)] = n
    expected, lt_all, tax = set(), set(), {}
    for line in zlines(os.path.join(mdir, "genomes.tsv.zst")):
        c = line.rstrip("\n").split("\t")
        if c[0] == "locustag":
            continue
        lt_all.add(c[0])
        tax[c[0]] = (c[4], c[5], c[6])
        if c[14] == "True":
            expected.add(c[0])
    prefix_to_lt = {lt: lt for lt in lt_all}
    for lt, pre in alias.items():
        prefix_to_lt[pre] = lt
    print("searched files", per_chunk)
    dups = sum(1 for v in seen.values() if v > 1)
    print("unique genomes searched", len(seen), "duplicates", dups)
    print("status", dict(status))
    miss, extra = expected - set(seen), set(seen) - expected
    print("expected (has_proteins) genomes", len(expected), "missing", len(miss), "extra", len(extra))
    print("proteins searched", nprot, "bad id prefixes (raw, vs locustag)", nbad)
    bad_in_alias = sum(v for k, v in bad_by_genome.items() if k in alias)
    bad_other = {k: v for k, v in bad_by_genome.items() if k not in alias}
    alias_all_bad = all(bad_by_genome.get(k) == prot_by_genome.get(k) for k in alias)
    print("bad prefixes in the aliased genomes", bad_in_alias, "(equals all their proteins:", alias_all_bad, ")",
          "bad prefixes in other genomes", sum(bad_other.values()), "genomes", len(bad_other))
    print("aliased genomes (proteins):", {k: prot_by_genome.get(k) for k in alias})
    if len(seen) != len(expected) or dups or miss or extra or set(status) != {"searched"} or bad_other or not alias_all_bad:
        ok = False

    rows = collections.Counter()
    prots = collections.defaultdict(set)
    genomes = collections.defaultdict(set)
    maxs, mins = {}, {}
    scores = collections.defaultdict(list)
    prot_steps = collections.defaultdict(set)
    all_g = set()
    unmapped = collections.Counter()
    path_g = collections.defaultdict(set)
    step_tax = collections.defaultdict(lambda: collections.Counter())
    for f in sorted(glob.glob(os.path.join(sdir, "candidates.chunk*.zst"))):
        hdr = None
        for line in zlines(f):
            if line.startswith("#"):
                continue
            c = line.rstrip("\n").split("\t")
            if hdr is None:
                hdr = c
                ip, isc, ist = hdr.index("protein_id") if "protein_id" in hdr else 0, None, hdr.index("step_id")
                isc = [i for i, h in enumerate(hdr) if h in ("score", "full_score", "dom_score", "best_score", "seq_score")]
                isc = isc[0] if isc else 2
                continue
            pid, step, score = c[ip], c[ist], float(c[isc])
            pre = pid.split("_")[0]
            g = prefix_to_lt.get(pre)
            if g is None:
                unmapped[pre] += 1
                g = "UNMAPPED:" + pre
            rows[step] += 1
            prots[step].add(pid)
            genomes[step].add(g)
            all_g.add(g)
            path_g[step_path[step]].add(g)
            prot_steps[pid].add(step)
            maxs[step] = max(maxs.get(step, -1), score)
            mins[step] = min(mins.get(step, 1e18), score)
            scores[step].append(score)
            if g in tax:
                step_tax[step][tax[g][1] or tax[g][0]] += 1
    print("candidate prefixes not in table or alias:", dict(unmapped))
    if unmapped:
        ok = False
    print("score column used:", hdr[isc], "; header:", hdr)
    tot = sum(rows.values())
    unk = sorted(set(rows) - set(step_path))
    print("steps in candidates not in the table:", unk)
    n_expect_g = len(expected)
    with open(os.path.join(odir, "candidates_per_step.tsv"), "w") as o:
        w = csv.writer(o, delimiter="\t", lineterminator="\n")
        w.writerow(["pathway", "step", "min_score", "rows", "unique_proteins", "genomes_with_candidate", "fraction_of_genomes",
                    "min_score_seen", "median_score", "max_score", "projected_rows_timing_chunk", "ratio_observed_to_projection"])
        for s in sorted(step_path, key=lambda s: (step_path[s], -rows[s])):
            r = rows[s]
            p = proj.get(s)
            w.writerow([step_path[s], s, min_score[s], r, len(prots[s]), len(genomes[s]), f"{len(genomes[s]) / n_expect_g:.3f}",
                        mins.get(s, ""), statistics.median(scores[s]) if scores[s] else "", maxs.get(s, ""),
                        "" if p is None else f"{p:.0f}", "" if not p else f"{r / p:.2f}"])
        w.writerow(["ALL", "total", "", tot, len(prot_steps), len(all_g), f"{len(all_g) / n_expect_g:.3f}", "", "", "", "", ""])
    print("total rows", tot, "unique proteins", len(prot_steps), "genomes with >=1 candidate", len(all_g))
    for p in sorted(set(step_path.values())):
        st = [s for s in step_path if step_path[s] == p]
        up = set().union(*[prots[s] for s in st])
        print(p, "steps", len(st), "rows", sum(rows[s] for s in st), "unique proteins", len(up), "genomes", len(path_g[p]))
    for s in sorted(step_path, key=lambda s: -rows[s]):
        pj = proj.get(s)
        print(f"{step_path[s]:24s} {s:28s} floor {min_score[s]:8.1f} rows {rows[s]:7d} prot {len(prots[s]):7d} genomes {len(genomes[s]):6d} "
              f"({len(genomes[s]) / n_expect_g:.1%}) max {maxs.get(s)} proj {pj}")
    multi = collections.Counter(len(v) for v in prot_steps.values())
    print("proteins by number of steps hit", dict(sorted(multi.items())))
    pair = collections.Counter()
    for ss in prot_steps.values():
        if len(ss) >= 2:
            pair[tuple(sorted(ss))] += 1
    print("top step combinations on one protein (>=2 steps):")
    for k, v in pair.most_common(40):
        print("  ", v, k)
    with open(os.path.join(odir, "step_combinations.tsv"), "w") as o:
        o.write("n_proteins\tsteps\n")
        for k, v in pair.most_common():
            o.write(f"{v}\t{';'.join(k)}\n")
    with open(os.path.join(odir, "top_classes_per_step.tsv"), "w") as o:
        o.write("step\tclass_or_phylum\trows\n")
        for s in sorted(step_path):
            for k, v in step_tax[s].most_common(5):
                o.write(f"{s}\t{k}\t{v}\n")
    print("CHECK", "PASS" if ok else "FAIL")


main()
