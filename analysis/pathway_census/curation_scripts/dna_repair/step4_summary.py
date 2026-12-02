#!/usr/bin/env python3.12
"""Check and summarise a chunked BFD search of the DNA repair and damage-sensing steps (census steps 3 and 4).

Adapted from curation_scripts/melanin_myco_step4_summary.py of the branch pathway-census-melanin-myco (same
checks). Python 3.12 standard library only; zstd files are read with `zstd -dc`. No BASH_SOURCE.

Usage, from analysis/pathway_census:
  /usr/bin/python3.12 curation_scripts/dna_repair/step4_summary.py <search_dir> <genome_table.tsv.zst> \
      <prefix_aliases.tsv> <min_scores.tsv> <step_pathway.tsv> <out_dir> [<projection.tsv>]

<search_dir> holds candidates.chunk*.zst, searched.chunk*.tsv and timing.chunk*.tsv of bin/search_chunk.py.
<genome_table> has the columns locustag and has_proteins (results/manifests/genomes.tsv.zst).
<prefix_aliases.tsv> has locustag and alias_prefix: genomes whose protein file now uses another id prefix.
<projection.tsv> (optional) has step and projected_rows, from the 200-genome timing chunk.

Checks printed to stdout (the caller saves them as summary.txt):
  every expected genome searched once, statuses, proteins searched, bad id prefixes before and after the alias.
A genome with bad id prefixes is "explained" when it is in the alias table. After the alias, candidate rows are
mapped to the genome table locustag.
Tables in <out_dir>:
  candidates_per_step.tsv   rows, unique proteins, genomes with a hit, share of searched genomes, scores, flags
  jobs.tsv                  per chunk: genomes, proteins, candidate rows, seconds
  proteins_per_n_steps.tsv  proteins by the number of steps they hit
  step_pairs_shared_proteins.tsv  pairs of steps that share proteins (top 60)

Labels (PROPOSED rules, stated in the step 4 note):
  search_hit_only  the rule floor is below 50 bits (owner decision 5 of 2026-11-26: reported as search hits only)
  zero_hits        no row
  nearly_every_genome  a hit in at least 95% of the searched genomes
"""
import collections
import csv
import glob
import os
import statistics
import subprocess
import sys

LOW_FLOOR = 50.0
NEARLY_ALL = 0.95


def zlines(path):
    p = subprocess.Popen(["zstd", "-dc", path], stdout=subprocess.PIPE, text=True)
    yield from p.stdout
    p.wait()


def tsv(path):
    return list(csv.DictReader(open(path), delimiter="\t"))


def main():
    sdir, gtab, aliases, minscores, steppw, odir = sys.argv[1:7]
    projfile = sys.argv[7] if len(sys.argv) > 7 else None
    os.makedirs(odir, exist_ok=True)
    alias = {r["alias_prefix"]: r["locustag"] for r in tsv(aliases)}
    aliased = set(alias.values())
    ms = {r["step"]: float(r["min_score"]) for r in tsv(minscores)}
    pw = {r["step"]: r["pathway"] for r in tsv(steppw)}
    proj = {r["step"]: float(r["projected_rows"]) for r in tsv(projfile)} if projfile else {}

    seen, status = collections.Counter(), collections.Counter()
    nprot = nbad = 0
    bad_genomes, per_chunk, chunk_prot = {}, {}, {}
    for f in sorted(glob.glob(os.path.join(sdir, "searched.chunk*.tsv"))):
        n = p = 0
        for line in open(f):
            if line.startswith("#") or line.startswith("locustag"):
                continue
            c = line.rstrip("\n").split("\t")
            seen[c[0]] += 1
            status[c[2]] += 1
            nprot += int(c[3])
            p += int(c[3])
            nbad += int(c[4])
            if int(c[4]):
                bad_genomes[c[0]] = (int(c[4]), int(c[3]))
            n += 1
        per_chunk[os.path.basename(f)] = n
        chunk_prot[os.path.basename(f).split(".")[1]] = (n, p)
    expected = set()
    hdr = None
    for line in zlines(gtab):
        c = line.rstrip("\n").split("\t")
        if hdr is None:
            hdr = c
            continue
        if c[hdr.index("has_proteins")] == "True":
            expected.add(c[hdr.index("locustag")])
    unexplained = {g: v for g, v in bad_genomes.items() if g not in aliased}
    print("searched files", per_chunk)
    print("unique genomes searched", len(seen), "duplicates", sum(1 for v in seen.values() if v > 1))
    print("status", dict(status))
    print("expected (has_proteins) genomes", len(expected), "missing", len(expected - set(seen)), "extra", len(set(seen) - expected))
    print("proteins searched", nprot)
    print("bad id prefixes before the alias:", nbad, "proteins in", len(bad_genomes), "genomes", dict(bad_genomes))
    print("bad id prefixes after the alias (genomes not in the alias table):", sum(v[0] for v in unexplained.values()),
          "proteins in", len(unexplained), "genomes", dict(unexplained))

    rows = collections.Counter()
    prots, genomes, scores = collections.defaultdict(set), collections.defaultdict(set), collections.defaultdict(list)
    per_genome = collections.defaultdict(collections.Counter)
    prot_steps = collections.defaultdict(set)
    chunk_rows = collections.Counter()
    unmapped = collections.Counter()
    for f in sorted(glob.glob(os.path.join(sdir, "candidates.chunk*.zst"))):
        ck = os.path.basename(f).split(".")[1]
        cols = None
        for line in zlines(f):
            if line.startswith("#"):
                continue
            c = line.rstrip("\n").split("\t")
            if cols is None:
                cols = c
                ip, isc, ist = cols.index("protein_id"), cols.index("score"), cols.index("step_id")
                continue
            pid, sc, st = c[ip], float(c[isc]), c[ist]
            pre = pid.split("_", 1)[0]
            g = alias.get(pre, pre)
            if g not in expected:
                unmapped[pre] += 1
            rows[st] += 1
            chunk_rows[ck] += 1
            prots[st].add(pid)
            genomes[st].add(g)
            per_genome[st][g] += 1
            scores[st].append(sc)
            prot_steps[pid].add(st)
    ng = len(seen)
    allg = set().union(*genomes.values()) if genomes else set()
    print("total rows", sum(rows.values()), "unique proteins", len(prot_steps), "genomes with >=1 candidate", len(allg))
    print("candidate rows whose prefix maps to no genome of the table after the alias:", sum(unmapped.values()), dict(unmapped))
    bypw = collections.defaultdict(lambda: [0, set(), set()])
    for st in ms:
        b = bypw[pw[st]]
        b[0] += rows[st]
        b[1] |= prots[st]
        b[2] |= genomes[st]
    for p, b in bypw.items():
        print(f"{p} rows {b[0]} unique proteins {len(b[1])} genomes {len(b[2])}")

    out = []
    for st in sorted(ms, key=lambda s: -rows[s]):
        sc = scores[st]
        n_g = len(genomes[st])
        cnt = sorted(per_genome[st].values())
        flags = []
        if ms[st] < LOW_FLOOR:
            flags.append("search_hit_only")
        if rows[st] == 0:
            flags.append("zero_hits")
        if ng and n_g / ng >= NEARLY_ALL:
            flags.append("nearly_every_genome")
        out.append(dict(
            step=st, pathway=pw[st], min_score=ms[st], rows=rows[st], unique_proteins=len(prots[st]),
            genomes_with_hit=n_g, genomes_searched=ng, share_of_genomes=round(n_g / ng, 4) if ng else "",
            mean_rows_per_genome_with_hit=round(rows[st] / n_g, 2) if n_g else "",
            median_rows_per_genome_with_hit=statistics.median(cnt) if cnt else "",
            max_rows_in_one_genome=cnt[-1] if cnt else "",
            score_min=min(sc) if sc else "", score_median=round(statistics.median(sc), 1) if sc else "",
            score_max=max(sc) if sc else "",
            rows_below_2x_floor=sum(1 for x in sc if x < 2 * ms[st]),
            projected_rows=round(proj[st]) if st in proj else "",
            ratio_to_projection=round(rows[st] / proj[st], 2) if proj.get(st) else "",
            flags=";".join(flags)))
    with open(os.path.join(odir, "candidates_per_step.tsv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(out[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(out)
    for r in out:
        print(f"{r['step']:<16} rows {r['rows']:>8} prot {r['unique_proteins']:>8} genomes {r['genomes_with_hit']:>6} "
              f"share {r['share_of_genomes']} floor {r['min_score']} median {r['score_median']} max {r['score_max']} "
              f"proj {r['projected_rows']} ratio {r['ratio_to_projection']} {r['flags']}")

    nsteps = collections.Counter(len(v) for v in prot_steps.values())
    with open(os.path.join(odir, "proteins_per_n_steps.tsv"), "w") as fh:
        fh.write("n_steps_hit\tproteins\n" + "".join(f"{k}\t{v}\n" for k, v in sorted(nsteps.items())))
    print("proteins by number of steps hit", dict(sorted(nsteps.items())))
    pairs = collections.Counter()
    for v in prot_steps.values():
        if len(v) > 1:
            v = sorted(v)
            for i in range(len(v)):
                for j in range(i + 1, len(v)):
                    pairs[(v[i], v[j])] += 1
    with open(os.path.join(odir, "step_pairs_shared_proteins.tsv"), "w") as fh:
        fh.write("step_a\tstep_b\tshared_proteins\tproteins_a\tproteins_b\n")
        for (a, b), n in pairs.most_common(60):
            fh.write(f"{a}\t{b}\t{n}\t{len(prots[a])}\t{len(prots[b])}\n")
    print("step pairs sharing proteins (top 25)", [(a, b, n) for (a, b), n in pairs.most_common(25)])

    jobs = []
    for f in sorted(glob.glob(os.path.join(sdir, "timing.chunk*.tsv"))):
        ck = os.path.basename(f).split(".")[1]
        t = {r["stage"]: r["seconds"] for r in tsv(f)}
        hs = sum(float(v) for k, v in t.items() if k.startswith("hmmsearch:"))
        jobs.append(dict(chunk=ck, genomes=chunk_prot.get(ck, ("", ""))[0], proteins=chunk_prot.get(ck, ("", ""))[1],
                         candidate_rows=chunk_rows[ck], total_seconds=t.get("total", ""),
                         stage_seconds=t.get("stage_and_count_proteins", ""), hmmsearch_seconds=round(hs, 1)))
    if jobs:
        with open(os.path.join(odir, "jobs.tsv"), "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(jobs[0]), delimiter="\t", lineterminator="\n")
            w.writeheader()
            w.writerows(jobs)
        for j in jobs:
            print("job", j)


if __name__ == "__main__":
    main()
