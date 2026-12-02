#!/usr/bin/env python3
"""Per-genome calls of the DNA repair steps from the dna_repair_v3 placements (PROVISIONAL).

Only steps with label `target` in step_labels.b100.PROVISIONAL.tsv are placed calls. A genome has a call when at least
one of its proteins has label `assigned` in assigned.<step>.PROVISIONAL.tsv. Steps labelled `family present` are listed in
family_present_steps.tsv and are not called. Denominator: the searched genomes (status `searched`) of the full search.
Genomes without protein files are not in the search and are never counted as absent.

Writes into --out-dir:
  genome_step_copies.tsv.zst   one row per searched genome; value per step = number of `assigned` proteins (0 = no call)
  step_calls_summary.tsv       per target step: pathway module, tree, flags, genomes with a call, share, copy-number summary
  family_present_steps.tsv     per family-present step: label reason, tree and HMM-hit genomes (not a call)
  step_module.tsv              step to pathway module (from pathways/dna_*.yaml, `id`), the agent's draft grouping
  presence_by_class.tsv        long: step, module, phylum, class, n_genomes, n_with_call, pct (classes with >= --class-cut genomes)
  presence_by_class_wide.tsv   classes in rows (taxonomy order), steps in columns, percent of genomes with a call
  class_cut_report.tsv         classes hidden by the cut and the genomes with no class label (hidden, counted)
Inputs are read as plain, .gz or .zst. Taxonomy comes from species.parquet (as bin/make_calls_table.py).
"""
from __future__ import annotations

import argparse
import csv
import glob
import gzip
import io
import subprocess
import sys
from collections import Counter, defaultdict
from pathlib import Path
from statistics import median

import pandas as pd
import yaml

PHYLUM_ORDER = ["Ascomycota", "Basidiomycota", "Mucoromycota", "Zoopagomycota", "Chytridiomycota", "Blastocladiomycota"]


def read_text(path):
    path = str(path)
    if path.endswith(".zst"):
        return subprocess.run(["zstd", "-dc", path], check=True, capture_output=True).stdout.decode()
    if path.endswith(".gz"):
        with gzip.open(path, "rt") as fh:
            return fh.read()
    return Path(path).read_text()


def read_tsv(path):
    lines = [l for l in read_text(path).splitlines() if l.strip() and not l.startswith("#")]
    return list(csv.DictReader(io.StringIO("\n".join(lines)), delimiter="\t"))


def write_tsv(path, rows, cols):
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def taxonomy_key(phylum, subphylum, cls):
    p = PHYLUM_ORDER.index(phylum) if phylum in PHYLUM_ORDER else len(PHYLUM_ORDER)
    return (p, phylum or "", subphylum or "", cls or "")


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--root", required=True, help="analysis/pathway_census")
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--taxonomy", required=True)
    ap.add_argument("--labels", default="results/step5/dna_repair_v3/step_labels.b100.PROVISIONAL.tsv")
    ap.add_argument("--v3-dir", default="results/step5/dna_repair_v3")
    ap.add_argument("--search-dir", default="results/search/dna_repair_full")
    ap.add_argument("--hits", default="results/search/dna_repair_merged_v2/search_hits_per_step.PROVISIONAL.tsv")
    ap.add_argument("--aliases", default="results/manifests/prefix_aliases.6rows.tsv")
    ap.add_argument("--pathways", default="pathways")
    ap.add_argument("--class-cut", type=int, default=25)
    a = ap.parse_args(argv)
    root, out = Path(a.root), Path(a.out_dir)
    out.mkdir(parents=True, exist_ok=True)

    labels = read_tsv(root / a.labels)
    target = [r for r in labels if r["label"] == "target"]
    famp = [r for r in labels if r["label"] != "target"]
    print(f"labels: {len(labels)} steps, {len(target)} target, {len(famp)} not target", file=sys.stderr)

    module = {}
    for f in sorted(glob.glob(str(root / a.pathways / "dna_*.yaml"))):
        d = yaml.safe_load(open(f))
        for s in d["steps"]:
            assert s["id"] not in module
            module[s["id"]] = d["id"]
    assert set(module) == {r["step"] for r in labels}, "step set differs from the pathway files"

    aliases = {r["alias_prefix"]: r["locustag"] for r in read_tsv(root / a.aliases)}
    srows = [r for f in sorted(glob.glob(str(root / a.search_dir / "searched.chunk*.tsv"))) for r in read_tsv(f)]
    status = defaultdict(set)
    for r in srows:
        status[r["locustag"]].add(r["status"])
    searched = sorted(g for g, s in status.items() if s == {"searched"})
    n_gen = len(searched)
    print(f"searched genomes: {n_gen} (of {len(status)} in searched files)", file=sys.stderr)
    sset = set(searched)

    tax = pd.read_parquet(a.taxonomy).drop_duplicates("LOCUSTAG").set_index("LOCUSTAG")

    steps = [r["step"] for r in target]
    src = {}
    copies = {}  # step -> Counter(genome -> n assigned proteins)
    outside = {}
    for r in target:
        s = r["step"]
        # rad6 (tree with curated decoys) was placed in results/step5/dna_repair/rad6, not in dna_repair_v3.
        p = root / a.v3_dir / r["tree"] / f"assigned.{s}.PROVISIONAL.tsv"
        if not p.exists():
            p = root / a.v3_dir.replace("dna_repair_v3", "dna_repair") / r["tree"] / f"assigned.{s}.PROVISIONAL.tsv"
        src[s] = str(p.relative_to(root))
        c, out_n = Counter(), 0
        for row in read_tsv(p):
            if row["label"] != "assigned":
                continue
            pre = row["protein_id"].split("_")[0]
            g = aliases.get(pre, pre)
            if g in sset:
                c[g] += 1
            else:
                out_n += 1
        copies[s], outside[s] = c, out_n
    if any(outside.values()):
        print("assigned proteins in genomes outside the searched set:", {k: v for k, v in outside.items() if v}, file=sys.stderr)

    # genome x step table
    rows = []
    for g in searched:
        t = tax.loc[g] if g in tax.index else None
        row = {"locustag": g,
               "phylum": "" if t is None or t["PHYLUM"] is None or t["PHYLUM"] != t["PHYLUM"] else t["PHYLUM"],
               "subphylum": "" if t is None or t["SUBPHYLUM"] is None or t["SUBPHYLUM"] != t["SUBPHYLUM"] else t["SUBPHYLUM"],
               "class": "" if t is None or t["CLASS"] is None or t["CLASS"] != t["CLASS"] else t["CLASS"]}
        for s in steps:
            row[s] = copies[s].get(g, 0)
        rows.append(row)
    cols = ["locustag", "phylum", "subphylum", "class", *steps]
    plain = out / "genome_step_copies.tsv"
    write_tsv(plain, rows, cols)
    subprocess.run(["zstd", "-q", "-T1", "-f", "--rm", str(plain), "-o", str(plain) + ".zst"], check=True)

    # per-step summary
    hits = {r["step"]: r for r in read_tsv(root / a.hits)}
    summ = []
    for r in target:
        s = r["step"]
        vals = sorted(copies[s].values())
        n = len(vals)
        summ.append({
            "step": s, "module": module[s], "tree": r["tree"], "flag_unstable_leaf_set": r["flag_unstable_leaf_set"],
            "genomes_searched": n_gen, "genomes_with_call": n, "pct_with_call": round(100 * n / n_gen, 2),
            "assigned_proteins": sum(vals), "median_copies_among_genomes_with_call": median(vals) if n else "",
            "mean_copies_among_genomes_with_call": round(sum(vals) / n, 3) if n else "", "max_copies": vals[-1] if n else "",
            "genomes_with_2plus_copies": sum(v >= 2 for v in vals),
            "hmm_hit_genomes": hits[s]["genomes"] if s in hits else "", "assigned_file": src[s],
        })
    write_tsv(out / "step_calls_summary.tsv", summ, list(summ[0]))
    write_tsv(out / "step_module.tsv", [{"step": r["step"], "module": module[r["step"]], "label": r["label"]} for r in labels],
              ["step", "module", "label"])
    fp = []
    for r in famp:
        s = r["step"]
        fp.append({"step": s, "module": module[s], "tree": r["tree"], "label": r["label"], "reason": r["reason"],
                   "hmm_hit_genomes": hits[s]["genomes"] if s in hits else "",
                   "hmm_hit_share_of_searched": hits[s]["share_of_23376"] if s in hits else "", "treatment": r["treatment"]})
    write_tsv(out / "family_present_steps.tsv", fp, list(fp[0]))

    # presence by class
    df = pd.DataFrame(rows)
    groups = df.groupby(["phylum", "subphylum", "class"], dropna=False)
    long_rows, hidden_rows = [], []
    nolabel = int((df["class"] == "").sum())
    order = sorted([k for k in groups.groups if k[2] != ""], key=lambda k: taxonomy_key(*k))
    shown = []
    for k in order:
        sub = df.loc[groups.groups[k]]
        n = len(sub)
        if n < a.class_cut:
            hidden_rows.append({"phylum": k[0], "subphylum": k[1], "class": k[2], "n_genomes": n, "reason": f"fewer than {a.class_cut} genomes"})
            continue
        shown.append((k, sub))
        for s in steps:
            w = int((sub[s] > 0).sum())
            long_rows.append({"step": s, "module": module[s], "phylum": k[0], "subphylum": k[1], "class": k[2],
                              "n_genomes": n, "n_with_call": w, "pct": round(100 * w / n, 1)})
    write_tsv(out / "presence_by_class.tsv", long_rows,
              ["step", "module", "phylum", "subphylum", "class", "n_genomes", "n_with_call", "pct"])
    wide = []
    for k, sub in shown:
        row = {"phylum": k[0], "subphylum": k[1], "class": k[2], "n_genomes": len(sub)}
        for s in steps:
            row[s] = round(100 * float((sub[s] > 0).mean()), 1)
        wide.append(row)
    write_tsv(out / "presence_by_class_wide.tsv", wide, ["phylum", "subphylum", "class", "n_genomes", *steps])
    hidden_rows.append({"phylum": "", "subphylum": "", "class": "(no label)", "n_genomes": nolabel,
                        "reason": "no class label; hidden from the tables, counted here"})
    shown_n = sum(len(sub) for _, sub in shown)
    hidden_rows.append({"phylum": "", "subphylum": "", "class": "(shown classes)", "n_genomes": shown_n,
                        "reason": f"{len(shown)} classes with >= {a.class_cut} genomes"})
    hidden_rows.append({"phylum": "", "subphylum": "", "class": "(all searched genomes)", "n_genomes": n_gen, "reason": "denominator"})
    write_tsv(out / "class_cut_report.tsv", hidden_rows, ["phylum", "subphylum", "class", "n_genomes", "reason"])
    print(f"classes shown {len(shown)}, hidden {len(hidden_rows) - 3}, no label {nolabel}, shown genomes {shown_n}", file=sys.stderr)


if __name__ == "__main__":
    main()
