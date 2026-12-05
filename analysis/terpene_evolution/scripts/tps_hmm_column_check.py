#!/usr/bin/env python3
"""Position-specific motif check for TPS candidates, using Pfam profile columns.

Replaces the whole-protein regex for the candidates that matter. The profile consensus is
searched for the motif (DD..D for class I, D.DD for class II). Each candidate protein is aligned
to the profile with hmmalign. The residues in the aligned match columns for those profile nodes
are then read directly.

Inputs:
  /srv/projects/db/pfam/current/Pfam-A.hmm  (Pfam 38.2, cluster copy, HMMER3 pressed)
  results/tps_candidate_motifs.tsv (gene_id, class_screen, ...) for class I/II candidates
Outputs:
  results/tps_hmm_column_check.tsv
  results/tps_hmm_column_check_summary.txt

Requires: module hmmer/3.4 (hmmfetch, hmmemit, hmmalign).
Limits: a profile column match is evidence the residue sits where the family profile puts the
catalytic motif. It is not a catalytic test. The profile is for the Pfam family, which itself may
not cover every divergent TPS. Read results as leads.
"""
import csv
import gzip
import os
import re
import subprocess
import sys
from collections import Counter

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
PFAM_HMM = "/srv/projects/db/pfam/current/Pfam-A.hmm"
WORK = os.path.join(ROOT, "refs", "hmm_work")
CANDS = os.path.join(ROOT, "results", "tps_candidate_motifs.tsv")
SEQDB = "/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/seqdb/genomes.tsv"
OUT = os.path.join(ROOT, "results", "tps_hmm_column_check.tsv")
SUM = os.path.join(ROOT, "results", "tps_hmm_column_check_summary.txt")
# Pfam 38.2 names used by the candidate list (tps_candidate_motifs.tsv, column pfams):
# Terpene_syn_C_2 (PF19086, 280 candidate hits) and Terpene_synth_C (PF03936, 63 hits).
# SQHop_cyclase_C (PF13243) has DxDD at node 67 (DVDD); the TPS profiles have no DxDD node.
FAMILIES = ["Terpene_syn_C_2", "Terpene_synth_C", "SQHop_cyclase_C"]


def fetch_family_hmm(name, workdir):
    """Extract one profile from the Pfam-A library by short name. Returns path or None."""
    out = os.path.join(workdir, name + ".hmm")
    subprocess.run(["hmmfetch", "-o", out, PFAM_HMM, name], check=True, capture_output=True)
    return out if os.path.getsize(out) > 0 else None


def consensus(hmm):
    """Match-state consensus string; index i (0-based) is HMM node i+1."""
    res = subprocess.run(["hmmemit", "-c", hmm], capture_output=True, text=True, check=True)
    return "".join(line.strip() for line in res.stdout.splitlines() if not line.startswith(">"))


def motif_nodes(cons):
    """1-based node numbers for each motif start. Class I DDxxD = DD..D, class II DxDD = D.DD."""
    hits = {"DDxxD": [], "DxDD": []}
    for m in re.finditer(r"(?=DD..D)", cons):
        hits["DDxxD"].append(m.start() + 1)
    for m in re.finditer(r"(?=D.DD)", cons):
        hits["DxDD"].append(m.start() + 1)
    return hits


def proteome_paths():
    paths = {}
    with open(SEQDB) as fh:
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if len(p) >= 3:
                paths[p[0]] = p[2]
    return paths


def read_sequences(gene_genome):
    by_genome = {}
    for gid, g in gene_genome.items():
        by_genome.setdefault(g, set()).add(gid)
    paths = proteome_paths()
    seqs = {}
    for g, ids in by_genome.items():
        p = paths.get(g)
        if not p or not os.path.exists(p):
            continue
        with gzip.open(p, "rt") as fh:
            cur, buf = None, []
            for line in fh:
                if line.startswith(">"):
                    if cur in ids:
                        seqs[cur] = "".join(buf)
                    head = line[1:].split()[0]
                    cur = head[:-3] if head.endswith("-T1") else head
                    buf = []
                elif cur in ids:
                    buf.append(line.strip())
            if cur in ids:
                seqs[cur] = "".join(buf)
    return seqs


def parse_a2m(path):
    """Return {name: list of match-state characters}. In A2M, uppercase and '-' are match states
    (one per HMM node, in order). Lowercase letters and '.' are insert columns and are skipped.
    So match_states[k-1] is the residue at HMM node k."""
    out, name, buf = {}, None, []

    def flush():
        if name is not None:
            out[name] = [c for c in "".join(buf) if c.isupper() or c == "-"]

    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith(">"):
                flush()
                name, buf = line[1:].split()[0], []
            elif line:
                buf.append(line)
    flush()
    return out


def main():
    cands = [r for r in csv.DictReader(open(CANDS), delimiter="\t")
             if r["class_screen"] in ("class_I_candidate", "class_II_candidate")]
    gene_genome = {r["gene_id"]: r["genome"] for r in cands}
    gene_class = {r["gene_id"]: r["class_screen"] for r in cands}
    seqs = read_sequences(gene_genome)
    os.makedirs(WORK, exist_ok=True)
    if True:
        wd = WORK
        fa = os.path.join(wd, "cands.fa")
        with open(fa, "w") as fh:
            for gid in gene_genome:
                if gid in seqs:
                    # '*' (stop symbol in the proteome) is dropped by hmmalign, which shifts every
                    # later residue index. Write it as X so residue positions match the sequence.
                    fh.write(f">{gid}\n{seqs[gid].replace('*', 'X')}\n")
        summary = []
        rows = []
        for fam in FAMILIES:
            hmm = fetch_family_hmm(fam, wd)
            if not hmm:
                summary.append(f"{fam}: not found in Pfam-A")
                continue
            cons = consensus(hmm)
            nodes = motif_nodes(cons)
            a2m = os.path.join(wd, fam + ".a2m")
            subprocess.run(["hmmalign", "--outformat", "A2M", "-o", a2m, hmm, fa], check=True)
            aln = parse_a2m(a2m)
            summary.append(f"{fam}: consensus length {len(cons)}; DDxxD start nodes {nodes['DDxxD']}; "
                           f"DxDD start nodes {nodes['DxDD']}")
            for gid in gene_genome:
                if gid not in aln:
                    rows.append({"gene_id": gid, "family": fam, "class_screen": gene_class[gid],
                                 "motif": "", "node_start": "", "residues": "", "status": "not_aligned"})
                    continue
                a = aln[gid]
                for motif, starts in nodes.items():
                    for s in starts:
                        res = "".join(a[s - 1 + k] for k in range(5 if motif == "DDxxD" else 4))
                        if motif == "DDxxD":
                            ok = res[0] == "D" and res[1] == "D" and res[4] == "D"
                        else:
                            ok = res[0] == "D" and res[2] == "D" and res[3] == "D"
                        rows.append({"gene_id": gid, "family": fam, "class_screen": gene_class[gid],
                                     "motif": motif, "node_start": s, "residues": res,
                                     "status": "motif_at_profile_nodes" if ok else "no_motif_at_nodes"})
        with open(OUT, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=["gene_id", "family", "class_screen", "motif",
                                               "node_start", "residues", "status"], delimiter="\t")
            w.writeheader()
            w.writerows(rows)
        counts = Counter((r["family"], r["status"]) for r in rows)
        with open(SUM, "w") as fh:
            fh.write("\n".join(summary) + "\n")
            fh.write(f"candidates (class I or II): {len(gene_genome)}; with protein sequence: {len(seqs)}\n")
            for k, v in sorted(counts.items()):
                fh.write(f"  {k[0]} {k[1]}: {v} rows\n")
    print(open(SUM).read())


if __name__ == "__main__":
    sys.exit(main())
