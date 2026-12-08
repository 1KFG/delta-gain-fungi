#!/usr/bin/env python3
"""Map the DDxx[DE] motif of each TPS lead onto its best experimental (PDB) Foldseek hit.

For each lead and each structure set (Boltz-2 top model, AF3 top model):
  1. Take the PDB hit with the highest query TM-score (qtmscore) from results/foldseek/align_<set>_pdb.tsv.
  2. Walk the aligned columns (qaln, taln). Build query residue -> target residue maps (1-based indices
     into each structure's observed residue list).
  3. Motif query residues: profile nodes 10, 11, 14 (results/tps_motif_position.tsv; same as the geometry scripts).
  4. Check: query residue names must be D, D, D/E; the target residue letter at each mapped position must
     equal the aligned letter. Report the fraction of aligned columns with matching letters.
  5. Target auth residue numbers and names at the mapped motif positions. CA-CA and carboxylate O-O distances
     in the target between the mapped residues. These are compared with the lead distances (Boltz, AF3).
Target structures are downloaded from RCSB (refs/foldseek/target/<pdb>.cif) when absent.
Outputs: results/foldseek/motif_map_<set>.tsv (one row per lead), results/foldseek/motif_map_<set>_columns.tsv.gz.
Limit: the alignment maps sequence positions, not catalytic function. The distances in the experimental
structure show whether the mapped Asp residues sit at the same geometry as in the reference. They do not
test function.
"""
import csv
import gzip
import os
import subprocess
import sys

import numpy as np
from Bio.PDB.MMCIFParser import MMCIFParser
from Bio.PDB.Polypeptide import three_to_index, index_to_one

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import tps_motif_position as mp  # noqa: E402

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
A2M = os.path.join(ROOT, "refs", "hmm_work", "Terpene_syn_C_2.a2m")
RES = os.path.join(ROOT, "results")
TGT = os.path.join(ROOT, "refs", "foldseek", "target")
LEADS = ["F9AA3594_007059", "FE07DE89_001247", "F1A56572_007291", "F030C0CF_010588", "F761510C_008657"]
ONE = {"ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H",
       "ILE": "I", "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P", "SER": "S", "THR": "T", "TRP": "W",
       "TYR": "Y", "VAL": "V"}


def sequence(lead):
    import json
    j = json.load(open(os.path.join(ROOT, "refs", "af3", "inputs", lead + ".json")))
    return j["sequences"][0]["protein"]["sequence"]


def target_file(pdb):
    os.makedirs(TGT, exist_ok=True)
    path = os.path.join(TGT, pdb + ".cif")
    if not os.path.exists(path):
        subprocess.run(["curl", "-s", "-o", path, f"https://files.rcsb.org/download/{pdb}.cif"], check=True)
    return path


def observed_residues(chain):
    """Residues with a CA atom, in chain order, as Foldseek indexes them (standard amino acids)."""
    out = []
    for r in chain.get_residues():
        if r.id[0] == " " and "CA" in r and r.get_resname() in ONE:
            out.append(r)
    return out


def walk(qaln, taln, qstart, tstart):
    """Yield (qpos, tpos, qletter, tletter) for aligned non-gap columns. Positions are 1-based."""
    qp, tp = qstart, tstart
    for qa, ta in zip(qaln, taln):
        if qa == "-" and ta == "-":
            continue
        if qa != "-" and ta != "-":
            yield qp, tp, qa, ta
        if qa != "-":
            qp += 1
        if ta != "-":
            tp += 1


def top_pdb_hits(set_name):
    best = {}
    path = os.path.join(RES, "foldseek", f"align_{set_name}_pdb.tsv")
    fields = ["query", "target", "qstart", "qend", "tstart", "tend", "qaln", "taln", "qtmscore", "ttmscore",
              "lddt", "pident", "evalue", "bits", "theader"]  # easy-search output has no header row
    for r in csv.DictReader(open(path), delimiter="\t", fieldnames=fields):
        q = r["query"].replace(".cif", "")
        if q not in LEADS:
            continue
        if q not in best or float(r["qtmscore"]) > float(best[q]["qtmscore"]):
            best[q] = r
    return best


def chain_of(theader_target):
    # e.g. 8h6u-assembly1_C
    return theader_target.split("-assembly")[0], theader_target.rsplit("_", 1)[1]


def dist(a, b):
    return float(np.linalg.norm(a - b))


def main(set_name):
    idx = mp.residue_index_map(A2M)
    hits = top_pdb_hits(set_name)
    summary, cols_out = [], []
    for lead in LEADS:
        h = hits[lead]
        qseq = sequence(lead)
        pdb, chain_id = chain_of(h["theader"].split()[0])
        tfile = target_file(pdb)
        tchain = MMCIFParser(QUIET=True).get_structure("t", tfile)[0][chain_id]
        tres = observed_residues(tchain)
        # Foldseek positions are 1-based indices into the observed residue list
        pairs = list(walk(h["qaln"], h["taln"], int(h["qstart"]), int(h["tstart"])))
        qmap = {}
        match = 0
        for qp, tp, qa, ta in pairs:
            if 1 <= tp <= len(tres):
                tl = ONE.get(tres[tp - 1].get_resname(), "X")
                match += (tl == ta)
            qmap[qp] = tp
            cols_out.append({"set": set_name, "lead": lead, "target": h["theader"].split()[0],
                             "qpos": qp, "tpos": tp, "qletter": qa, "tletter": ta})
        agree = match / len(pairs) if pairs else float("nan")
        p10, p11, p14 = idx[lead][10], idx[lead][11], idx[lead][14]
        motif_q = {"D10": p10, "D11": p11, "X14": p14}
        assert qseq[p10 - 1] == "D" and qseq[p11 - 1] == "D" and qseq[p14 - 1] in "DE", lead
        mapped = {k: qmap.get(v) for k, v in motif_q.items()}
        names, ca, ox_atoms = {}, {}, {}
        for k, tp in mapped.items():
            if tp is None:
                names[k] = "not aligned"
                continue
            r = tres[tp - 1]
            names[k] = f"{r.get_resname()}{r.id[1]}"
            ca[k] = r["CA"].coord
            ox_atoms[k] = [r[n].coord for n in ("OD1", "OD2", "OE1", "OE2") if n in r]
        def cd(a, b):
            return round(dist(ca[a], ca[b]), 2) if a in ca and b in ca else ""
        def od(a, b):
            if a in ox_atoms and b in ox_atoms and ox_atoms[a] and ox_atoms[b]:
                return round(min(dist(x, y) for x in ox_atoms[a] for y in ox_atoms[b]), 2)
            return ""
        summary.append({
            "set": set_name, "lead": lead, "target": h["theader"].split()[0], "qtmscore": h["qtmscore"],
            "pident": h["pident"], "evalue": h["evalue"],
            "motif_query_positions": f"{p10}/{p11}/{p14}",
            "target_D10": names["D10"], "target_D11": names["D11"], "target_X14": names["X14"],
            "aln_letter_agreement": round(agree, 3),
            "target_d_10_11": cd("D10", "D11"), "target_d_10_14": cd("D10", "X14"), "target_d_11_14": cd("D11", "X14"),
            "target_ox_10_11": od("D10", "D11"), "target_ox_10_14": od("D10", "X14"), "target_ox_11_14": od("D11", "X14"),
        })
        print(summary[-1])
    with open(os.path.join(RES, "foldseek", f"motif_map_{set_name}.tsv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(summary[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(summary)
    with gzip.open(os.path.join(RES, "foldseek", f"motif_map_{set_name}_columns.tsv.gz"), "wt") as fh:
        w = csv.DictWriter(fh, fieldnames=list(cols_out[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(cols_out)


if __name__ == "__main__":
    for s in ("boltz", "af3"):
        main(s)
