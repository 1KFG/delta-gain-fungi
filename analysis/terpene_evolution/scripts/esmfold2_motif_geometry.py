#!/usr/bin/env python3
"""Motif geometry of the ESMFold2 models (third predictor, no MSA) and agreement with Boltz-2 and AF3.

Input: refs/esmfold2/<lead>.pdb (scripts/esmfold2_predict.py); top Boltz and AF3 models as in
boltz_motif_geometry.py and af3_motif_geometry.py (results/af3_vs_boltz_summary.tsv gives the AF3 top sample).
Per lead: motif Calpha distances D10-D11, D10-X14, D11-X14; carboxylate O-O minima; pLDDT at the motif and
chain mean (ESMFold2 B-factor). Agreement: core Calpha RMSD (residues with pLDDT >= 70 in both models,
Kabsch on those residues) and motif Calpha RMSD, ESMFold vs Boltz top and ESMFold vs AF3 top.
Outputs: results/esmfold2_motif_geometry.tsv (one row per lead).
"""
import csv
import json
import os

import numpy as np
from Bio.PDB.PDBParser import PDBParser
from Bio.PDB.MMCIFParser import MMCIFParser

import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import tps_motif_position as mp  # noqa: E402

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
A2M = os.path.join(ROOT, "refs", "hmm_work", "Terpene_syn_C_2.a2m")
RES = os.path.join(ROOT, "results")
BOLTZ = os.path.join(ROOT, "refs", "boltz", "out")
AF3 = os.path.join(RES, "af3")
LEADS = ["F9AA3594_007059", "FE07DE89_001247", "F1A56572_007291", "F030C0CF_010588", "F761510C_008657"]


def chain_residues(path, pdb=False):
    parser = PDBParser(QUIET=True) if pdb else MMCIFParser(QUIET=True)
    s = parser.get_structure("m", path)
    chain = next(iter(s[0].get_chains()))
    return {r.id[1]: r for r in chain.get_residues() if "CA" in r}


def kabsch(P, Q):
    pc, qc = P.mean(0), Q.mean(0)
    U, _, Vt = np.linalg.svd((P - pc).T @ (Q - qc))
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    R = Vt.T @ np.diag([1, 1, d]) @ U.T
    return R, qc - R @ pc


def geom(res, p10, p11, p14):
    def ca(p):
        return res[p]["CA"].coord
    def ox(p):
        return [res[p][n].coord for n in ("OD1", "OD2", "OE1", "OE2") if n in res[p]]
    def omin(a, b):
        A, B = ox(a), ox(b)
        return min(float(np.linalg.norm(x - y)) for x in A for y in B) if A and B else float("nan")
    d = lambda a, b: float(np.linalg.norm(ca(a) - ca(b)))
    b = [res[p]["CA"].get_bfactor() for p in (p10, p11, p14)]
    return {"d_10_11": d(p10, p11), "d_10_14": d(p10, p14), "d_11_14": d(p11, p14),
            "ox_10_14": omin(p10, p14), "plddt_motif": float(np.mean(b))}


def agree(a, b, p10, p11, p14):
    common = sorted(set(a) & set(b))
    P = np.array([a[i]["CA"].coord for i in common])
    Q = np.array([b[i]["CA"].coord for i in common])
    core = [k for k, i in enumerate(common) if a[i]["CA"].get_bfactor() >= 70 and b[i]["CA"].get_bfactor() >= 70]
    R, t = kabsch(P[core], Q[core])
    core_rmsd = float(np.sqrt(np.mean(np.linalg.norm((P[core] @ R.T + t) - Q[core], axis=1) ** 2)))
    R2, t2 = kabsch(P, Q)
    moved = P @ R2.T + t2
    idx = [common.index(p) for p in (p10, p11, p14) if p in common]
    motif_rmsd = float(np.sqrt(np.mean(np.linalg.norm(moved[idx] - Q[idx], axis=1) ** 2))) if len(idx) == 3 else float("nan")
    return round(core_rmsd, 2), round(motif_rmsd, 2)


def main():
    idx = mp.residue_index_map(A2M)
    summary = {r["lead"]: r for r in csv.DictReader(open(os.path.join(RES, "af3_vs_boltz_summary.tsv")), delimiter="\t")}
    bg = list(csv.DictReader(open(os.path.join(RES, "boltz_motif_geometry.tsv")), delimiter="\t"))
    rows = []
    for lead in LEADS:
        p10, p11, p14 = idx[lead][10], idx[lead][11], idx[lead][14]
        e = chain_residues(os.path.join(ROOT, "refs", "esmfold2", lead + ".pdb"), pdb=True)
        g = geom(e, p10, p11, p14)
        top_b = max((r for r in bg if r["lead"] == lead), key=lambda r: float(r["confidence_score"]))["model"]
        b = chain_residues(os.path.join(BOLTZ, f"boltz_results_{lead}", "predictions", lead, f"{lead}_model_{top_b}.cif"))
        af_s = summary[lead]["af3_sample"]
        a = chain_residues(os.path.join(AF3, lead, lead, f"seed-1_sample-{af_s}", f"{lead}_seed-1_sample-{af_s}_model.cif"))
        core_b, motif_b = agree(e, b, p10, p11, p14)
        core_a, motif_a = agree(e, a, p10, p11, p14)
        rows.append({
            "lead": lead, "esmfold_d_10_11": round(g["d_10_11"], 2), "esmfold_d_10_14": round(g["d_10_14"], 2),
            "esmfold_d_11_14": round(g["d_11_14"], 2), "esmfold_ox_10_14": round(g["ox_10_14"], 2),
            "esmfold_plddt_motif": round(g["plddt_motif"], 1),
            "boltz_top_model": top_b, "core_rmsd_vs_boltz": core_b, "motif_rmsd_vs_boltz": motif_b,
            "af3_top_sample": af_s, "core_rmsd_vs_af3": core_a, "motif_rmsd_vs_af3": motif_a,
        })
        print(rows[-1], flush=True)
    with open(os.path.join(RES, "esmfold2_motif_geometry.tsv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(rows)


if __name__ == "__main__":
    main()
