#!/usr/bin/env python3
"""Motif Asp geometry and pLDDT for Boltz-2 models of the five TPS leads.

Motif: DDxx[DE] at profile nodes 10, 11, 14 of Terpene_syn_C_2 (residue indices from
tps_motif_position.residue_index_map, 1-based protein positions).
Per model (5 samples per lead): CA-CA distances D10-D11, D10-X14, D11-X14 (Angstrom); minimum distance
between carboxylate oxygens (OD1/OD2 or OE1/OE2) for the same pairs;
pLDDT (B-factor, 0-100) at the motif residues and the whole-chain mean; residue names checked.
Output: results/boltz_motif_geometry.tsv (per model) and results/boltz_motif_geometry_summary.tsv.
"""
import csv
import glob
import json
import os
import sys

from Bio.PDB.MMCIFParser import MMCIFParser

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import tps_motif_position as mp  # noqa: E402

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
A2M = os.path.join(ROOT, "refs", "hmm_work", "Terpene_syn_C_2.a2m")
BOLTZ = os.path.join(ROOT, "refs", "boltz", "out")
RES = os.path.join(ROOT, "results")
LEADS = ["F9AA3594_007059", "FE07DE89_001247", "F1A56572_007291", "F030C0CF_010588", "F761510C_008657"]
THREE = {"D": "ASP", "E": "GLU"}


def sequence(lead):
    j = json.load(open(os.path.join(ROOT, "refs", "af3", "inputs", lead + ".json")))
    return j["sequences"][0]["protein"]["sequence"]


def main():
    idx = mp.residue_index_map(A2M)
    rows = []
    for lead in LEADS:
        seq = sequence(lead)
        p10, p11, p14 = idx[lead][10], idx[lead][11], idx[lead][14]
        res_seq = {"D10": seq[p10 - 1], "D11": seq[p11 - 1], "X14": seq[p14 - 1]}
        assert res_seq["D10"] == "D" and res_seq["D11"] == "D" and res_seq["X14"] in "DE", (lead, res_seq)
        cifs = sorted(glob.glob(os.path.join(BOLTZ, f"boltz_results_{lead}", "predictions", lead, f"{lead}_model_*.cif")))
        for cif in cifs:
            model = int(cif.rsplit("_model_", 1)[1].split(".")[0])
            s = MMCIFParser(QUIET=True).get_structure(lead, cif)
            chain = next(iter(next(iter(s)).get_chains()))
            res = {r.id[1]: r for r in chain.get_residues()}
            def ca(pos):
                r = res[pos]
                return r["CA"].coord, r.get_resname(), r["CA"].get_bfactor()
            c10, n10, b10 = ca(p10)
            c11, n11, b11 = ca(p11)
            c14, n14, b14 = ca(p14)
            d = lambda a, b: float(((a - b) ** 2).sum() ** 0.5)
            def carboxyl(pos):
                r = res[pos]
                return [r[n].coord for n in ("OD1", "OD2", "OE1", "OE2") if n in r]
            def min_ox(pa, pb):
                oa, ob = carboxyl(pa), carboxyl(pb)
                return min(d(x, y) for x in oa for y in ob) if oa and ob else float("nan")
            allb = [a.get_bfactor() for a in chain.get_atoms() if a.get_id() == "CA"]
            conf = json.load(open(os.path.join(os.path.dirname(cif), f"confidence_{lead}_model_{model}.json")))
            rows.append({
                "lead": lead, "model": model, "p10": p10, "p11": p11, "p14": p14,
                "res_names": f"{n10}/{n11}/{n14}",
                "d_10_11": round(d(c10, c11), 2), "d_10_14": round(d(c10, c14), 2), "d_11_14": round(d(c11, c14), 2),
                "ox_10_11": round(min_ox(p10, p11), 2), "ox_10_14": round(min_ox(p10, p14), 2), "ox_11_14": round(min_ox(p11, p14), 2),
                "plddt_motif_mean": round((b10 + b11 + b14) / 3, 1),
                "plddt_chain_mean": round(sum(allb) / len(allb), 1),
                "confidence_score": round(conf["confidence_score"], 3),
                "ptm": round(conf["ptm"], 3),
            })
            print(rows[-1])
    with open(os.path.join(RES, "boltz_motif_geometry.tsv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    summ = []
    for lead in LEADS:
        rs = [r for r in rows if r["lead"] == lead]
        def rng(k):
            v = [r[k] for r in rs]
            return f"{min(v)}-{max(v)}"
        best = max(rs, key=lambda r: r["confidence_score"])
        summ.append({"lead": lead, "n_models": len(rs), "top_model": best["model"],
                     "d_10_11_range": rng("d_10_11"), "d_10_14_range": rng("d_10_14"), "d_11_14_range": rng("d_11_14"),
                     "ox_10_11_range": rng("ox_10_11"), "ox_10_14_range": rng("ox_10_14"), "ox_11_14_range": rng("ox_11_14"),
                     "plddt_motif_range": rng("plddt_motif_mean"), "plddt_chain_range": rng("plddt_chain_mean"),
                     "confidence_range": rng("confidence_score")})
    with open(os.path.join(RES, "boltz_motif_geometry_summary.tsv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(summ[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(summ)
    for s in summ:
        print(s)


if __name__ == "__main__":
    main()
