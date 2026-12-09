#!/usr/bin/env python3
"""Third structure predictor for the five TPS leads: ESMFold2 (esm 3.5.0, local weights).

ESMFold2 takes no MSA. It is independent of the ColabFold MSA used for Boltz-2 and AF3, so it tests
whether the motif geometry depends on the shared MSA. Sequences: refs/af3/inputs/<lead>.json.
Outputs: refs/esmfold2/<lead>.pdb (pLDDT in the B-factor column, 0 to 100).
Run inside the esm module (see refs/esmfold2/run_esmfold2.sbatch).
"""
import json
import os

import torch
from esm.models.esmfold2.model import EsmFold2Model

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
WEIGHTS = "/srv/projects/db/esm/esmfold2_weights"
OUT = os.path.join(ROOT, "refs", "esmfold2")
LEADS = ["F9AA3594_007059", "FE07DE89_001247", "F1A56572_007291", "F030C0CF_010588", "F761510C_008657"]


def main():
    os.makedirs(OUT, exist_ok=True)
    model = EsmFold2Model.from_pretrained(WEIGHTS, device="cuda", dtype=torch.float32)
    model.eval()
    for lead in LEADS:
        seq = json.load(open(os.path.join(ROOT, "refs", "af3", "inputs", lead + ".json")))["sequences"][0]["protein"]["sequence"]
        with torch.no_grad():
            pdb = model.infer_protein_as_pdb(seq)
        with open(os.path.join(OUT, lead + ".pdb"), "w") as fh:
            fh.write(pdb)
        print("wrote", lead, len(seq), flush=True)


if __name__ == "__main__":
    main()
