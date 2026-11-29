#!/usr/bin/env python3
"""Write steps.config.tsv (step, source) per pathway module for the gain/loss runs.

Steps: label `target` in step_labels.b100.PROVISIONAL.tsv. Module: `id` of the pathways/dna_*.yaml file that lists the step
(each of the 81 steps is in exactly one file). Source: assigned.<step>.PROVISIONAL.tsv of results/step5/dna_repair_v3/<tree>,
or results/step5/dna_repair/<tree> when the v3 folder has none (rad6, placed with curated decoys).
Also writes step_module_target.tsv (step, module, tree, source).
"""
import argparse
import csv
import glob
from pathlib import Path

import yaml


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--root", required=True)
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--labels", default="results/step5/dna_repair_v3/step_labels.b100.PROVISIONAL.tsv")
    a = ap.parse_args()
    root, out = Path(a.root), Path(a.out_dir)
    module = {}
    for f in sorted(glob.glob(str(root / "pathways" / "dna_*.yaml"))):
        d = yaml.safe_load(open(f))
        for s in d["steps"]:
            assert s["id"] not in module
            module[s["id"]] = d["id"]
    labels = list(csv.DictReader(open(root / a.labels), delimiter="\t"))
    by_mod, allrows = {}, []
    for r in labels:
        if r["label"] != "target":
            continue
        s, t = r["step"], r["tree"]
        p = Path("results/step5/dna_repair_v3") / t / f"assigned.{s}.PROVISIONAL.tsv"
        if not (root / p).exists():
            p = Path("results/step5/dna_repair") / t / f"assigned.{s}.PROVISIONAL.tsv"
        assert (root / p).exists(), p
        by_mod.setdefault(module[s], []).append((s, str(p)))
        allrows.append((s, module[s], t, str(p)))
    for m, rows in by_mod.items():
        (out / m).mkdir(parents=True, exist_ok=True)
        with open(out / m / "steps.config.tsv", "w") as fh:
            fh.write("step\tsource\n")
            for s, p in rows:
                fh.write(f"{s}\t{p}\n")
    with open(out / "step_module_target.tsv", "w") as fh:
        fh.write("step\tmodule\ttree\tsource\n")
        for r in allrows:
            fh.write("\t".join(r) + "\n")
    print({m: len(v) for m, v in by_mod.items()})


if __name__ == "__main__":
    main()
