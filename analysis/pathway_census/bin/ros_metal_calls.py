#!/usr/bin/env python3
"""Per-genome calls by step for the ROS and metal topics, from the placement results (owner rules of 2026-11-28/29).

A step is a PLACED step only when its current label in step_labels.tsv is `target` (rows whose status starts with
`carried forward`; rows marked RECORD ONLY are ignored). A genome has a placed call for a step when at least one protein of
the genome has label `assigned` in the step's assigned.<step>.PROVISIONAL.tsv. Steps labelled `family present` get a hit
column only (at least one candidate row of the step in the search); they are not used in gain/loss.
Owner ruling of 2026-11-29: Fet3 hits near ABR1 are not MCO-ABR1 type. By default, assigned mco_abr1 proteins that also have a
ferroxidase_fet3 candidate row ("dual-hit") are removed from the mco_abr1 call. The proteins are listed in
mco_abr1_fet3_dual_removed.tsv. The filtered table is written as mco_abr1_no_fet3dual.assigned.tsv.zst and used as the step source.
Option --keep-fet3-dual restores the earlier rule (no removal).
sod_cuzn uses the floor-140 table: sod2_joint rows plus the 1,070 rows of sod2_floor_rest (label assigned = our_clade target).

Outputs (--out-dir):
  sod_cuzn_floor140.assigned.tsv.zst   merged assigned table in the format of assigned.*.PROVISIONAL.tsv
  step_use.tsv                         per step: label, tree, use (placed / family present), source file, rows, genomes
  genome_calls.tsv.zst                 one row per genome of the genome table (24,363): taxonomy, searched flag, per-step 0/1
  mco_abr1_no_fet3dual.assigned.tsv.zst, mco_abr1_fet3_dual_removed.tsv   (unless --keep-fet3-dual)
  steps.config.ros.tsv, steps.config.metals.tsv   (step, source) for bin/make_calls_table.py
  presence_by_class_<topic>.tsv        percent of searched genomes with a call, per class with >= --min-n genomes
  presence_by_class_<topic>.notes.tsv  genomes in hidden groups ((no label), classes below the cut)
Inputs may be plain or .zst. Nothing here is a biology claim.
"""
from __future__ import annotations

import argparse
import csv
import glob
import io
import subprocess
import sys
from collections import defaultdict
from pathlib import Path

import pandas as pd

TOPICS = {  # steps by pathway of step_pathway.tsv; MCO steps (melanin ids) go with the metals (owner to confirm)
    "ros": {"placed": ["sod_cuzn", "sod_cu_only", "nox_a", "nox_b"], "family": ["ferric_reductase"]},
    "metals": {"placed": ["ccs1", "pca1_cd_atpase", "nrps_fusarinine_type", "nrps_coprinoferrin_type",
                          "laccase_abr2", "mco_abr1", "laccase_diphenol"],
               "family": ["cu_atpase_p1b", "ferric_reductase", "nrps_ferrichrome_type", "ferroxidase_fet3"]},
}
LINEAGE = ["PHYLUM", "SUBPHYLUM", "CLASS"]


def read_text(path):
    path = str(path)
    if path.endswith(".zst"):
        return subprocess.run(["zstd", "-dc", path], check=True, capture_output=True).stdout.decode()
    return Path(path).read_text()


def read_tsv(path):
    lines = [l for l in read_text(path).splitlines() if l.strip() and not l.startswith("#")]
    return pd.read_csv(io.StringIO("\n".join(lines)), sep="\t", dtype=str, keep_default_na=False)


def current_labels(step_labels):
    """step -> (rule_label, tree) from rows whose status starts with `carried forward`. Raises on two such rows for a step."""
    cur = {}
    for _, r in step_labels.iterrows():
        if r["status"].startswith("carried forward"):
            if r["step"] in cur:
                raise ValueError(f"two current rows for {r['step']}")
            cur[r["step"]] = (r["rule_label"], r["tree"])
    return cur


def merge_sod(joint_assigned, rest_assign):
    """Merged sod_cuzn rows: all rows of sod2_joint plus the rows of the floor rest not already there."""
    a = read_tsv(joint_assigned)
    r = read_tsv(rest_assign)
    r = r[~r["query"].isin(set(a["protein_id"]))]
    add = pd.DataFrame({"protein_id": r["query"], "step_id": "sod_cuzn", "support": r["our_lwr"],
                        "label": ["assigned" if c == "target" else "unassigned" for c in r["our_clade"]],
                        "fusion_candidate": "False"})
    return pd.concat([a, add], ignore_index=True), len(a), len(r)


def genome_of(pid, aliases):
    p = pid.split("_")[0]
    return aliases.get(p, p)


def class_table(df, steps, family, min_n):
    """Rows per CLASS with >= min_n searched genomes, in taxonomy order (phylum by size, subphylum, class)."""
    s = df[df["searched"] == 1]
    groups = {k: g for k, g in s.groupby(s["CLASS"].replace("", "(no label)"))}
    nops = df[(df["searched"] == 0)].groupby(df["CLASS"].replace("", "(no label)")).size().to_dict()
    phylum_n = s.groupby("PHYLUM").size().to_dict()
    rows, hidden = [], []
    for k, g in groups.items():
        if k == "(no label)" or len(g) < min_n:
            hidden.append((k, len(g)))
            continue
        row = {"PHYLUM": g["PHYLUM"].iloc[0], "SUBPHYLUM": g["SUBPHYLUM"].iloc[0], "CLASS": k, "n_searched": len(g),
               "n_no_protein_file": int(nops.get(k, 0))}
        for st in steps:
            row[f"{st}_n"] = int(g[st].sum())
            row[f"{st}_pct"] = round(100 * g[st].sum() / len(g), 1)
        for st in family:
            row[f"{st}_hit_family_present_n"] = int(g[f"{st}__hit"].sum())
            row[f"{st}_hit_family_present_pct"] = round(100 * g[f"{st}__hit"].sum() / len(g), 1)
        rows.append(row)
    rows.sort(key=lambda r: (-phylum_n.get(r["PHYLUM"], 0), r["PHYLUM"], r["SUBPHYLUM"], r["CLASS"]))
    return rows, hidden


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--root", required=True, help="analysis/pathway_census")
    ap.add_argument("--taxonomy", required=True, help="species.parquet")
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--min-n", type=int, default=25)
    ap.add_argument("--keep-fet3-dual", action="store_true",
                    help="keep assigned mco_abr1 proteins that also have a ferroxidase_fet3 candidate row (default: remove them)")
    a = ap.parse_args(argv)
    root = Path(a.root).resolve()
    st5 = root / "results/step5/ros_metal"
    out = Path(a.out_dir).resolve()
    out.mkdir(parents=True, exist_ok=True)

    aliases = dict(zip(*[read_tsv(root / "prefix_aliases.ros_metal.tsv")[c] for c in ("alias_prefix", "locustag")]))
    labels = read_tsv(st5 / "step_labels.tsv")
    cur = current_labels(labels)
    # Owner rulings: nox_a, nox_b and pca1_cd_atpase keep `target` regardless of the rule.
    for s in ("nox_a", "nox_b", "pca1_cd_atpase"):
        cur[s] = ("target", cur[s][1])
    # Tree folder per step (current rows only)
    tree_of = {s: t for s, (_, t) in cur.items()}
    wanted = {s for t in TOPICS.values() for s in t["placed"] + t["family"]}
    for t in TOPICS.values():
        for s in t["placed"]:
            assert cur[s][0] == "target", (s, cur[s])
        for s in t["family"]:
            assert cur[s][0] == "family present", (s, cur[s])

    # sources
    sod_all, n_joint, n_rest = merge_sod(st5 / "sod2_joint/assigned.sod_cuzn.PROVISIONAL.tsv", st5 / "sod2_floor_rest/assign.sod_cuzn.tsv")
    sod_path = out / "sod_cuzn_floor140.assigned.tsv"
    sod_all.to_csv(sod_path, sep="\t", index=False)
    subprocess.run(["zstd", "-q", "-f", "--rm", str(sod_path)], check=True)
    sod_zst = out / "sod_cuzn_floor140.assigned.tsv.zst"
    sources = {}
    for s in wanted:
        if s == "sod_cuzn":
            sources[s] = sod_zst
        elif cur[s][0] == "target":
            sources[s] = st5 / tree_of[s] / f"assigned.{s}.PROVISIONAL.tsv"

    # Fet3 dual-hit removal for mco_abr1 (owner ruling 2026-11-29)
    fet3 = set()
    for f in sorted(glob.glob(str(root / "results/search/ros_metal_full/candidates.chunk*.tsv.zst"))):
        d = read_tsv(f)
        fet3 |= set(d.loc[d["step_id"] == "ferroxidase_fet3", "protein_id"])
    if not a.keep_fet3_dual:
        m = read_tsv(sources["mco_abr1"])
        dual = m[(m["label"] == "assigned") & m["protein_id"].isin(fet3)]
        dual[["protein_id", "step_id", "support", "label"]].assign(genome=[genome_of(x, aliases) for x in dual["protein_id"]]) \
            .to_csv(out / "mco_abr1_fet3_dual_removed.tsv", sep="\t", index=False)
        mp = out / "mco_abr1_no_fet3dual.assigned.tsv"
        m[~m["protein_id"].isin(set(dual["protein_id"]))].to_csv(mp, sep="\t", index=False)
        subprocess.run(["zstd", "-q", "-f", "--rm", str(mp)], check=True)
        sources["mco_abr1"] = out / "mco_abr1_no_fet3dual.assigned.tsv.zst"
        print(f"mco_abr1: removed {len(dual)} assigned dual-hit proteins of {len(m[m['label'] == 'assigned'])} assigned", file=sys.stderr)

    # genomes
    gt = read_tsv(root / "results/manifests/genomes.tsv.zst")
    searched = set()
    for f in sorted(glob.glob(str(root / "results/search/ros_metal_full/searched.chunk*.tsv"))):
        d = read_tsv(f)
        searched |= set(d.loc[d["status"] == "searched", "locustag"])
    tax = pd.read_parquet(a.taxonomy).drop_duplicates("LOCUSTAG").set_index("LOCUSTAG")
    df = pd.DataFrame({"locustag": gt["locustag"]})
    for c in LINEAGE:
        df[c] = [("" if (g not in tax.index or tax.at[g, c] is None or tax.at[g, c] != tax.at[g, c]) else str(tax.at[g, c])) for g in df["locustag"]]
    df["has_proteins"] = gt["has_proteins"].values
    df["searched"] = df["locustag"].isin(searched).astype(int)
    gset = set(df["locustag"])
    use_rows = []
    for s, p in sorted(sources.items()):
        d = read_tsv(p)
        asg = d[d["label"] == "assigned"]
        gs = {genome_of(x, aliases) for x in asg["protein_id"]}
        miss = gs - gset
        assert not miss, (s, list(miss)[:3])
        df[s] = df["locustag"].isin(gs).astype(int)
        use_rows.append({"step": s, "label": cur[s][0], "tree": tree_of[s], "use": "placed call (gain/loss)", "source": str(p.relative_to(root)),
                         "rows": len(d), "rows_assigned": len(asg), "genomes_with_call": len(gs & searched)})
    # hits for family-present steps
    fam = sorted({s for t in TOPICS.values() for s in t["family"]})
    hitg = defaultdict(set)
    for f in sorted(glob.glob(str(root / "results/search/ros_metal_full/candidates.chunk*.tsv.zst"))):
        d = read_tsv(f)
        d = d[d["step_id"].isin(fam)]
        for step, pid in zip(d["step_id"], d["protein_id"]):
            hitg[step].add(genome_of(pid, aliases))
    for s in fam:
        df[f"{s}__hit"] = df["locustag"].isin(hitg[s]).astype(int)
        use_rows.append({"step": s, "label": cur[s][0], "tree": tree_of[s], "use": "family present (hit only; not in gain/loss)",
                         "source": "results/search/ros_metal_full/candidates.chunk*.PROVISIONAL.tsv.zst", "rows": "", "rows_assigned": "",
                         "genomes_with_call": len(hitg[s] & searched)})
    pd.DataFrame(use_rows).to_csv(out / "step_use.tsv", sep="\t", index=False)
    df.to_csv(out / "genome_calls.tsv", sep="\t", index=False)
    subprocess.run(["zstd", "-q", "-f", "--rm", str(out / "genome_calls.tsv")], check=True)

    for topic, t in TOPICS.items():
        with open(out / f"steps.config.{topic}.tsv", "w") as fh:
            fh.write("step\tsource\n")
            for s in t["placed"]:
                fh.write(f"{s}\t{sources[s]}\n")
        rows, hidden = class_table(df, t["placed"], t["family"], a.min_n)
        cols = list(rows[0].keys())
        with open(out / f"presence_by_class_{topic}.tsv", "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", lineterminator="\n")
            w.writeheader()
            w.writerows(rows)
        with open(out / f"presence_by_class_{topic}.notes.tsv", "w") as fh:
            fh.write("group\tn_searched_genomes\treason_hidden\n")
            for k, n in sorted(hidden, key=lambda x: -x[1]):
                fh.write(f"{k}\t{n}\t{'no class label' if k == '(no label)' else f'fewer than {a.min_n} searched genomes'}\n")
    print(f"genomes {len(df)}, searched {int(df['searched'].sum())}, sod merged {len(sod_all)} rows (joint {n_joint}, rest added {n_rest})", file=sys.stderr)


if __name__ == "__main__":
    main()
