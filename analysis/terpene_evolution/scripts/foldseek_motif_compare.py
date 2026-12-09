#!/usr/bin/env python3
"""Compare the motif geometry of the Boltz-2 and AF3 top models with the reference structure that each lead maps to.

Inputs:
  results/foldseek/motif_map_boltz.tsv, motif_map_af3.tsv   (scripts/foldseek_motif_map.py)
  results/boltz_motif_geometry.tsv    (per Boltz sample; top = highest confidence_score)
  results/af3_motif_geometry.tsv      (per AF3 sample; top = af3_sample in results/af3_vs_boltz_summary.tsv)
Output: results/foldseek/motif_compare_reference.tsv, and a Markdown table on stdout.
Distances: CA-CA and minimum carboxylate O-O, Angstrom. Residue order: D10, D11, X14.
The reference residues are those of the best PDB hit for that model. The two models of one lead can map to
different references (F761510C), so the comparison is per lead and per model.
"""
import csv
import os

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
RES = os.path.join(ROOT, "results")


def read(path):
    return list(csv.DictReader(open(path), delimiter="\t"))


def main():
    bm = {r["lead"]: r for r in read(os.path.join(RES, "foldseek", "motif_map_boltz.tsv"))}
    am = {r["lead"]: r for r in read(os.path.join(RES, "foldseek", "motif_map_af3.tsv"))}
    bg = read(os.path.join(RES, "boltz_motif_geometry.tsv"))
    ag = read(os.path.join(RES, "af3_motif_geometry.tsv"))
    summ = {r["lead"]: r for r in read(os.path.join(RES, "af3_vs_boltz_summary.tsv"))}
    rows = []
    for lead in bm:
        top_b = max((r for r in bg if r["lead"] == lead), key=lambda r: float(r["confidence_score"]))
        top_a = next(r for r in ag if r["lead"] == lead and r["sample"] == summ[lead]["af3_sample"])
        b, a = bm[lead], am[lead]
        rows.append({
            "lead": lead,
            "boltz_ref": b["target"], "af3_ref": a["target"],
            "ref_motif_boltz": f"{b['target_D10']}/{b['target_D11']}/{b['target_X14']}",
            "ref_motif_af3": f"{a['target_D10']}/{a['target_D11']}/{a['target_X14']}",
            "ref_d_10_14": b["target_d_10_14"], "ref_ox_10_14": b["target_ox_10_14"],
            "ref_d_10_11": b["target_d_10_11"], "ref_d_11_14": b["target_d_11_14"],
            "boltz_d_10_14": top_b["d_10_14"], "boltz_ox_10_14": top_b["ox_10_14"],
            "boltz_d_10_11": top_b["d_10_11"], "boltz_d_11_14": top_b["d_11_14"],
            "af3_d_10_14": top_a["d_10_14"], "af3_ox_10_14": top_a["ox_10_14"],
            "af3_d_10_11": top_a["d_10_11"], "af3_d_11_14": top_a["d_11_14"],
            "af3_ref_d_10_14": a["target_d_10_14"], "af3_ref_ox_10_14": a["target_ox_10_14"],
        })
    out = os.path.join(RES, "foldseek", "motif_compare_reference.tsv")
    with open(out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    print("| Lead | Reference (Boltz / AF3) | Reference motif (D10/D11/X14) | Ref D10–X14 (Å) | Boltz top D10–X14 (Å) | AF3 top D10–X14 (Å) | Ref O–O (Å) | Boltz top O–O (Å) | AF3 top O–O (Å) |")
    print("|---|---|---|---|---|---|---|---|---|")
    for r in rows:
        ref = r["boltz_ref"] if r["boltz_ref"] == r["af3_ref"] else f"{r['boltz_ref']} / {r['af3_ref']}"
        refm = r["ref_motif_boltz"] if r["ref_motif_boltz"] == r["ref_motif_af3"] else f"{r['ref_motif_boltz']} / {r['ref_motif_af3']}"
        ref_ox = r["ref_ox_10_14"] if r["boltz_ref"] == r["af3_ref"] else f"{r['ref_ox_10_14']} / {r['af3_ref_ox_10_14']}"
        ref_d = r["ref_d_10_14"] if r["boltz_ref"] == r["af3_ref"] else f"{r['ref_d_10_14']} / {r['af3_ref_d_10_14']}"
        print(f"| {r['lead']} | {ref} | {refm} | {ref_d} | {r['boltz_d_10_14']} | {r['af3_d_10_14']} | {ref_ox} | {r['boltz_ox_10_14']} | {r['af3_ox_10_14']} |")
    print(f"\nwrote {out}")


if __name__ == "__main__":
    main()
