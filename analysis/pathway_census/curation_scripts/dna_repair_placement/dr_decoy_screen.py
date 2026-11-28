#!/usr/bin/python3.12
"""Alignability screen of the curated decoys of the 27 single-family steps (PROVISIONAL, 2026-11-27). Run from analysis/pathway_census with hmmer loaded.
Rule (as the ROS/metal runs): a decoy is kept when the best domain of the step HMM against it (E <= 1000) has at least 10 bits and covers at least 0.5 of the HMM.
Kept decoys are cut to that domain (+20). Output: results/step5/dna_repair2/decoys_<step>/{kept.faa, screen.tsv}; summary table decoy_screen.PROVISIONAL.tsv."""
import csv, os, subprocess, sys
from pathlib import Path
steps = sys.argv[1:]
pw = {r["step"]: r["pathway"] for r in csv.DictReader(open("results/step3/dna_repair_all/step_pathway.tsv"), delimiter="\t")}
base = Path("results/step5/dna_repair2"); base.mkdir(parents=True, exist_ok=True)
rows = []
for s in steps:
    d = base / f"decoys_{s}"; d.mkdir(exist_ok=True)
    src = Path(f"refs/{pw[s]}/decoys/{s}.faa")
    hmm = f"results/step3/dna_repair_all/hmms_all/{s}.PROVISIONAL.hmm"
    if not src.exists() or not src.read_text().strip():
        rows.append([s, pw[s], 0, 0, ""]); continue
    subprocess.run(["/usr/bin/python3.12", "bin/filter_decoys_for_tree.py", "--decoys", str(src), "--hmm", hmm, "--min-score", "10", "--min-coverage", "0.5", "--coverage-mode", os.environ.get("DR_COVMODE", "best"),
                    "--out-fasta", str(d / "kept_full.faa"), "--out-table", str(d / "screen.tsv")], check=True, stdout=subprocess.DEVNULL)
    n_in = src.read_text().count(">"); kept = (d / "kept_full.faa").read_text()
    n_k = kept.count(">")
    if n_k:
        subprocess.run(["/usr/bin/python3.12", "bin/cut_leaves_to_domain.py", "--fasta", str(d / "kept_full.faa"), "--hmm", hmm, "--out-fasta", str(d / "kept.faa"),
                        "--out-table", str(d / "cut.tsv")], check=True, stdout=subprocess.DEVNULL)
    else:
        (d / "kept.faa").write_text("")
    ids = [l[1:].split()[0] for l in (d / "kept.faa").read_text().splitlines() if l.startswith(">")]
    rows.append([s, pw[s], n_in, n_k, ",".join(ids)])
with open(base / "decoy_screen.PROVISIONAL.tsv", "w") as fo:
    fo.write("step\tpathway\tdecoys_listed\tdecoys_alignable\tkept_ids\n")
    for r in rows: fo.write("\t".join(map(str, r)) + "\n")
print(open(base / "decoy_screen.PROVISIONAL.tsv").read())
