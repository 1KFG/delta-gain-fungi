#!/usr/bin/env python3
"""Focused phylogeny: class I/II TPS and cyclase candidates plus reviewed fungal seeds.

Inputs:
  results/tps_candidate_motifs.tsv     70 regex class I/II candidates (class_screen column)
  refs/seed/fungal_tps_reviewed_ec4232.fasta   260 reviewed fungal EC 4.2.3.* (class I seeds)
  refs/seed/fungal_cyclase_reviewed_ec54.fasta  82 reviewed fungal cyclase seeds (class II)
Outputs:
  refs/phylo/tps_focused_input.fasta   all sequences, candidate IDs as-is, seeds as UniProt accession
  refs/phylo/tps_focused_labels.tsv    id, source (candidate/seed_I/seed_II), class, name
Alignment and tree are run by run_tps_focused_phylogeny.sh.
"""
import csv
import os
import re
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import tps_hmm_column_check as hc  # noqa: E402

ROOT = hc.ROOT
CAND = os.path.join(ROOT, "results", "tps_candidate_motifs.tsv")
SEED_I = os.path.join(ROOT, "refs", "seed", "fungal_tps_reviewed_ec4232.fasta")
SEED_II = os.path.join(ROOT, "refs", "seed", "fungal_cyclase_reviewed_ec54.fasta")
OUT_DIR = os.path.join(ROOT, "refs", "phylo")
OUT_FA = os.path.join(OUT_DIR, "tps_focused_input.fasta")
OUT_TSV = os.path.join(OUT_DIR, "tps_focused_labels.tsv")


# Non-terpene EC 4.2.3.* seeds (shared EC number with terpene cyclases). Removed by name.
NON_TERPENE = re.compile(r"Pentafunctional AROM|Chorismate synthase|Threonine synthase|H/ACA ribonucleoprotein|Bifunctional protein RIB2")


def read_fasta(path):
    seqs, name, buf = {}, None, []
    for line in open(path):
        line = line.rstrip()
        if line.startswith(">"):
            if name:
                seqs[name] = "".join(buf)
            name, buf = line[1:], []
        else:
            buf.append(line)
    if name:
        seqs[name] = "".join(buf)
    return seqs


def main():
    os.makedirs(OUT_DIR, exist_ok=True)
    cands = {}
    for r in csv.DictReader(open(CAND), delimiter="\t"):
        if r["class_screen"] in ("class_I_candidate", "class_II_candidate"):
            cands[r["gene_id"]] = (r["genome"], "I" if r["class_screen"] == "class_I_candidate" else "II")
    gene_genome = {g: gm for g, (gm, _) in cands.items()}
    cand_seqs = hc.read_sequences(gene_genome)
    rows, out = [], []
    for g, (gm, cls) in cands.items():
        s = cand_seqs.get(g)
        if not s:
            print("missing sequence:", g)
            continue
        out.append((g, s))
        rows.append((g, "candidate", cls, ""))
    removed = []
    for path, cls, tag in ((SEED_I, "I", "seed_I"), (SEED_II, "II", "seed_II")):
        for name, s in read_fasta(path).items():
            if NON_TERPENE.search(name):
                removed.append((tag, name))
                continue
            acc = name.split("|")[1] if "|" in name else name.split()[0]
            desc = name.split(" OS=")[0].split(" ", 1)[1] if " " in name.split(" OS=")[0] else ""
            out.append((acc, s))
            rows.append((acc, tag, cls, desc))
    with open(OUT_FA, "w") as fh:
        for i, s in out:
            fh.write(f">{i}\n{s}\n")
    with open(OUT_TSV, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["id", "source", "class", "name"])
        w.writerows(rows)
    with open(os.path.join(OUT_DIR, "removed_nonterpene_seeds.tsv"), "w") as fh:
        fh.write("source\tname\n")
        for tag, name in removed:
            fh.write(f"{tag}\t{name}\n")
    from collections import Counter
    print("removed non-terpene seeds:", len(removed))
    print("sequences:", len(out), Counter(r[1] for r in rows))
    leads = ["F9AA3594_007059", "FE07DE89_001247", "F1A56572_007291", "F030C0CF_010588", "F761510C_008657"]
    print("leads present:", [l for l in leads if l in dict(out)])


if __name__ == "__main__":
    main()
