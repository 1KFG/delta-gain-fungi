#!/usr/bin/env python3
"""Motif Asp geometry, pLDDT, and AF3-vs-Boltz fold agreement for the five TPS leads.

Same motif and metrics as boltz_motif_geometry.py, applied to AlphaFold 3 samples
(results/af3/<lead>/<lead>/seed-1_sample-N/<lead>_seed-1_sample-N_model.cif, 5 per lead).
Per lead, the top AF3 model is the sample with the highest ranking_score. The top Boltz model is
the one with the highest confidence_score. The two top models are compared by:
  - CA RMSD over all residues present in both (Kabsch superposition on CA atoms)
  - CA RMSD over the three motif residues, after the same superposition
  - CA RMSD over the core (residues with pLDDT >= 70 in both models), superposition refit on the core
Outputs: results/af3_motif_geometry.tsv (per AF3 model),
         results/af3_vs_boltz_summary.tsv (per lead, top models).
Limit: CA RMSD between two predicted structures shows agreement between predictions. It does not show accuracy.
"""
import csv
import glob
import json
import os
import sys

import numpy as np
from Bio.PDB.MMCIFParser import MMCIFParser

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import tps_motif_position as mp  # noqa: E402

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
A2M = os.path.join(ROOT, "refs", "hmm_work", "Terpene_syn_C_2.a2m")
AF3 = os.path.join(ROOT, "results", "af3")
BOLTZ = os.path.join(ROOT, "refs", "boltz", "out")
RES = os.path.join(ROOT, "results")
LEADS = ["F9AA3594_007059", "FE07DE89_001247", "F1A56572_007291", "F030C0CF_010588", "F761510C_008657"]


def sequence(lead):
    return json.load(open(os.path.join(ROOT, "refs", "af3", "inputs", lead + ".json")))["sequences"][0]["protein"]["sequence"]


def load_chain(cif):
    return next(iter(MMCIFParser(QUIET=True).get_structure("m", cif)[0].get_chains()))


def dist(a, b):
    return float(np.linalg.norm(a - b))


def kabsch(P, Q):
    """Return rotation R and translation t that map P onto Q (rows are points)."""
    pc, qc = P.mean(0), Q.mean(0)
    H = (P - pc).T @ (Q - qc)
    U, _, Vt = np.linalg.svd(H)
    dsign = np.sign(np.linalg.det(Vt.T @ U.T))
    D = np.diag([1, 1, dsign])
    R = Vt.T @ D @ U.T
    return R, qc - R @ pc


def main():
    idx = mp.residue_index_map(A2M)
    rows = []
    for lead in LEADS:
        seq = sequence(lead)
        p10, p11, p14 = idx[lead][10], idx[lead][11], idx[lead][14]
        assert seq[p10 - 1] == "D" and seq[p11 - 1] == "D" and seq[p14 - 1] in "DE", lead
        ranking = {int(r["sample"]): float(r["ranking_score"]) for r in
                   csv.DictReader(open(os.path.join(AF3, lead, lead, f"{lead}_ranking_scores.csv")))}
        cifs = sorted(glob.glob(os.path.join(AF3, lead, lead, "seed-1_sample-*", f"{lead}_seed-1_sample-*_model.cif")))
        for cif in cifs:
            sample = int(cif.rsplit("sample-", 1)[1].split("_")[0])
            chain = load_chain(cif)
            res = {r.id[1]: r for r in chain.get_residues()}

            def ca(pos):
                return res[pos]["CA"].coord, res[pos].get_resname(), res[pos]["CA"].get_bfactor()

            c10, n10, b10 = ca(p10)
            c11, n11, b11 = ca(p11)
            c14, n14, b14 = ca(p14)

            def carboxyl(pos):
                return [res[pos][n].coord for n in ("OD1", "OD2", "OE1", "OE2") if n in res[pos]]

            def min_ox(pa, pb):
                oa, ob = carboxyl(pa), carboxyl(pb)
                return min(dist(x, y) for x in oa for y in ob) if oa and ob else float("nan")

            allb = [a.get_bfactor() for a in chain.get_atoms() if a.get_id() == "CA"]
            rows.append({
                "lead": lead, "sample": sample, "p10": p10, "p11": p11, "p14": p14,
                "res_names": f"{n10}/{n11}/{n14}",
                "d_10_11": round(dist(c10, c11), 2), "d_10_14": round(dist(c10, c14), 2),
                "d_11_14": round(dist(c11, c14), 2),
                "ox_10_11": round(min_ox(p10, p11), 2), "ox_10_14": round(min_ox(p10, p14), 2),
                "ox_11_14": round(min_ox(p11, p14), 2),
                "plddt_motif_mean": round((b10 + b11 + b14) / 3, 1),
                "plddt_chain_mean": round(sum(allb) / len(allb), 1),
                "ranking_score": round(ranking[sample], 3),
            })
            print(rows[-1])
    with open(os.path.join(RES, "af3_motif_geometry.tsv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(rows)

    boltz = {(r["lead"], int(r["model"])): r for r in csv.DictReader(open(os.path.join(RES, "boltz_motif_geometry.tsv")), delimiter="\t")}
    comp = []
    for lead in LEADS:
        rs = [r for r in rows if r["lead"] == lead]
        top_af = max(rs, key=lambda r: r["ranking_score"])
        bm = max((k[1] for k in boltz if k[0] == lead), key=lambda m: float(boltz[(lead, m)]["confidence_score"]))
        bt = boltz[(lead, bm)]
        af_cif = os.path.join(AF3, lead, lead, f"seed-1_sample-{top_af['sample']}",
                              f"{lead}_seed-1_sample-{top_af['sample']}_model.cif")
        b_cif = os.path.join(BOLTZ, f"boltz_results_{lead}", "predictions", lead, f"{lead}_model_{bm}.cif")
        ca_af = {r.id[1]: (r["CA"].coord, r["CA"].get_bfactor()) for r in load_chain(af_cif).get_residues() if "CA" in r}
        ca_b = {r.id[1]: (r["CA"].coord, r["CA"].get_bfactor()) for r in load_chain(b_cif).get_residues() if "CA" in r}
        common = sorted(set(ca_af) & set(ca_b))
        P = np.array([ca_af[i][0] for i in common])
        Q = np.array([ca_b[i][0] for i in common])
        R, t = kabsch(P, Q)
        moved = P @ R.T + t
        per_res = np.linalg.norm(moved - Q, axis=1)
        rmsd_all = float(np.sqrt(np.mean(per_res ** 2)))
        mot = [top_af["p10"], top_af["p11"], top_af["p14"]]
        mot_idx = [common.index(i) for i in mot]
        rmsd_motif = float(np.sqrt(np.mean(per_res[mot_idx] ** 2)))
        # core: residues with pLDDT >= 70 in both models; superposition refit on the core only
        core = [k for k, i in enumerate(common) if ca_af[i][1] >= 70 and ca_b[i][1] >= 70]
        Pc, Qc = P[core], Q[core]
        Rc, tc = kabsch(Pc, Qc)
        rmsd_core = float(np.sqrt(np.mean(np.linalg.norm((Pc @ Rc.T + tc) - Qc, axis=1) ** 2)))
        comp.append({
            "lead": lead, "af3_sample": top_af["sample"], "af3_ranking_score": top_af["ranking_score"],
            "boltz_model": bm, "boltz_confidence_score": bt["confidence_score"],
            "n_common_ca": len(common), "ca_rmsd_all": round(rmsd_all, 2),
            "n_core_ca": len(core), "ca_rmsd_core_plddt70": round(rmsd_core, 2), "ca_rmsd_motif": round(rmsd_motif, 2),
            "d_10_14_af3": top_af["d_10_14"], "d_10_14_boltz": bt["d_10_14"],
            "ox_10_14_af3": top_af["ox_10_14"], "ox_10_14_boltz": bt["ox_10_14"],
            "plddt_motif_af3": top_af["plddt_motif_mean"], "plddt_motif_boltz": bt["plddt_motif_mean"],
            "plddt_chain_af3": top_af["plddt_chain_mean"], "plddt_chain_boltz": bt["plddt_chain_mean"],
        })
    with open(os.path.join(RES, "af3_vs_boltz_summary.tsv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(comp[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(comp)
    for c in comp:
        print(c)


if __name__ == "__main__":
    main()
