#!/usr/bin/env python3.12
"""Write a pathway YAML that holds steps of several pathways (one joint tree spans pathways), for assign_steps.py.
Usage: make_joint_pathway.py <out.yaml> <joint id> <pathway>/<step> ...   (run from analysis/pathway_census)
The file has verified: false, the steps copied unchanged, no routes. Only a loader input; nothing in pathways/ is changed."""
import sys
import yaml
out, jid, specs = sys.argv[1], sys.argv[2], sys.argv[3:]
steps = []
for sp in specs:
    pw, sid = sp.split("/")
    d = yaml.safe_load(open(f"pathways/{pw}.yaml"))
    hit = [s for s in d["steps"] if s["id"] == sid]
    assert len(hit) == 1, sp
    st = dict(hit[0]); st.pop("route", None); st.pop("fused_with", None)
    steps.append(st)
yaml.safe_dump({"id": jid, "verified": False, "routes": [], "steps": steps}, open(out, "w"), sort_keys=False)
print(len(steps), "steps ->", out)
