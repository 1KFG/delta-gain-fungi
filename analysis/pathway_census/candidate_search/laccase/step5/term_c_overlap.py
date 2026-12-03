#!/usr/bin/env python3.12
"""Term (c): proteins of the laccase_agaricomycotina target that are also in the target of another step's placement.
Other steps' placements are in the worktrees wt_step5b (33 folders) and wt_realdata (18 folders), not in this worktree. Run from analysis/pathway_census."""
import glob
import pandas as pd

B = "/bigdata/stajichlab/shared/projects/BFD/"
OTHER = [B + w + "/analysis/pathway_census/results/step5" for w in ("DeltaGain_Fungi_wt_step5b", "DeltaGain_Fungi_wt_realdata")]
OURS = "results/step5/melanin_laccase/laccase_agaricomycotina/placements_detail.tsv"
tg = set(pd.read_csv(OURS, sep="\t", usecols=["protein_id", "clade_call"]).query("clade_call=='target'").protein_id)
shared = set(); per = []
files = sorted(g for o in OTHER for g in glob.glob(o + "/**/placements_detail.tsv*", recursive=True))
for f in files:
    d = pd.read_csv(f, sep="\t", usecols=["protein_id", "clade_call"], dtype=str)
    s = tg & set(d[d.clade_call == "target"].protein_id)
    shared |= s
    if s:
        per.append((f.split("results/step5/")[1], len(s)))
print("placement files read:", len(files), "| target proteins:", len(tg), "| shared with another step's target:", len(shared),
      "| fraction exclusive:", round(1 - len(shared) / len(tg), 4))
for x in per[:15]:
    print(x)
