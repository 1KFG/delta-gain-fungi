#!/usr/bin/env python3
"""Write AlphaFold 3 input JSON for the five TPS leads, with the ColabFold MSAs that Boltz fetched.

Input: refs/boltz/out/boltz_results_<lead>/msa/<lead>_0.csv (key,sequence; first row is the query).
Output: refs/af3/inputs/<lead>.json (unpairedMsa = A3M text, no templates, no paired MSA)
        refs/af3/msa/<lead>.a3m
Stop symbol '*' is written as 'X' (AF3 does not accept '*').
"""
import csv
import json
import os

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
LEADS = ["F9AA3594_007059", "FE07DE89_001247", "F1A56572_007291", "F030C0CF_010588", "F761510C_008657"]


def main():
    for lead in LEADS:
        rows = list(csv.DictReader(open(os.path.join(ROOT, "refs", "boltz", "out", f"boltz_results_{lead}", "msa", f"{lead}_0.csv"))))
        query = rows[0]["sequence"].replace("-", "")
        seq = json.load(open(os.path.join(ROOT, "refs", "af3", "inputs", lead + ".json")))["sequences"][0]["protein"]["sequence"]
        seq = seq.replace("*", "X")
        assert query.upper() == seq.upper(), lead
        a3m_lines = []
        for i, r in enumerate(rows):
            a3m_lines.append(f">{lead}_{i}")
            a3m_lines.append(r["sequence"].replace("*", "X"))
        a3m = "\n".join(a3m_lines) + "\n"
        with open(os.path.join(ROOT, "refs", "af3", "msa", f"{lead}.a3m"), "w") as fh:
            fh.write(a3m)
        job = {
            "name": lead,
            "modelSeeds": [1],
            "sequences": [{"protein": {"id": "A", "sequence": seq, "unpairedMsa": a3m, "pairedMsa": "", "templates": []}}],
            "dialect": "alphafold3",
            "version": 2,
        }
        with open(os.path.join(ROOT, "refs", "af3", "inputs", lead + ".json"), "w") as fh:
            json.dump(job, fh, indent=1)
        print(lead, "msa rows", len(rows), "length", len(seq))


if __name__ == "__main__":
    main()
