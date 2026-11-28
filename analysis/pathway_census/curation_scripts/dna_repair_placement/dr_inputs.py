#!/usr/bin/python3.12
"""Inputs of one DNA repair joint tree (PROVISIONAL, 2026-11-27). Run from analysis/pathway_census; `module load hmmer/3.4 zstd` first.
Usage: dr_inputs.py <tree id>
Reads curation_scripts/dna_repair_placement/trees.tsv. Labelled leaves = the references of the steps of the tree and nothing else
(no decoys, no named members, no outgroups: owner answers 2026-11-27). Each reference is cut to the domain of its own step HMM with
bin/cut_leaves_to_domain.py (best domain, pad 20), the same cut as the candidates get.
Writes results/step5/dna_repair/inputs_<tree>/ (refs_<step>.faa, refs_all.faa, empty decoys_all.faa, joint pathway yaml)
and the candidate folders results/search/dr_<tree>/ (rows of the steps), dr_<tree>_union/ (one row per protein), pks_scores.tsv."""
import csv, os, subprocess, sys, yaml
from pathlib import Path
T = sys.argv[1]
rows = {r["tree"]: r for r in csv.DictReader(open("curation_scripts/dna_repair_placement/trees.tsv" if not os.environ.get("DR_TREES") else os.environ["DR_TREES"]), delimiter="\t")}
steps = rows[T]["steps"].split(",")
pw = {r["step"]: r["pathway"] for r in csv.DictReader(open("results/step3/dna_repair_all/step_pathway.tsv"), delimiter="\t")}
I = Path(f"results/step5/dna_repair/inputs_{T}"); I.mkdir(parents=True, exist_ok=True)
seen = {}
allrecs = []
for s in steps:
    src = f"refs/{pw[s]}/{s}.faa"
    cut = I / f"refs_{s}.faa"
    subprocess.run(["/usr/bin/python3.12", "bin/cut_leaves_to_domain.py", "--fasta", src, "--hmm",
                    f"results/step3/dna_repair_all/hmms_all/{s}.PROVISIONAL.hmm", "--out-fasta", str(cut),
                    "--out-table", str(I / f"refs_{s}.cut.tsv")], check=True)
    text = cut.read_text()
    for blk in text.split(">")[1:]:
        acc = blk.split()[0]
        if acc in seen:
            sys.exit(f"ERROR: reference {acc} in steps {seen[acc]} and {s}")
        seen[acc] = s
    allrecs.append(text)
(I / "refs_all.faa").write_text("".join(allrecs))
dec = ""
if os.environ.get("DR_DECOYS") == "1":  # curated decoys that passed dr_decoy_screen.py (kept.faa, cut to the domain), one folder per step
    for s_ in steps:
        f = Path(os.environ["DR_DECOYDIR"] + f"/{s_}/kept.faa") if os.environ.get("DR_DECOYDIR") else Path(f"results/step5/dna_repair2/decoys_{s_}/kept.faa")
        if f.exists():
            for blk in f.read_text().split(">")[1:]:  # UniProt headers sp|ACC|NAME -> bare accession as leaf id
                h, _, sq = blk.partition("\n"); w = h.split()[0]; acc = w.split("|")[1] if w.count("|") >= 2 else w
                dec += ">" + acc + " " + " ".join(h.split()[1:]) + "\n" + sq
(I / "decoys_all.faa").write_text(dec)
# joint pathway yaml for assign_steps
out = []
for s in steps:
    d = yaml.safe_load(open(f"pathways/{pw[s]}.yaml"))
    st = dict([x for x in d["steps"] if x["id"] == s][0]); st.pop("route", None); st.pop("fused_with", None)
    out.append(st)
yaml.safe_dump({"id": T, "verified": False, "routes": [], "steps": out}, open(I / "pathway.yaml", "w"), sort_keys=False)
subprocess.run(["/usr/bin/python3.12", "bin/pks_joint_candidates.py", "--in-dir", "results/search/dna_repair_merged_v2",
                "--steps", ",".join(steps), "--joint-id", T, "--steps-dir", f"results/search/dr_{T}",
                "--union-dir", f"results/search/dr_{T}_union", "--scores-out", f"results/search/dr_{T}/pks_scores.tsv"], check=True)
print("refs", len(seen), "steps", steps)
