#!/usr/bin/env python3.12
"""Score full-length proteins (FASTA) against the 9 family HMMs and call a family. Run from analysis/pathway_census with hmmer on PATH.
Usage: apply_classifier.py MCO_OUT QUERY_FAA GROUPS_TSV OUT_TSV
Call rule: best-scoring family, valid only if (best score >= the lowest own-family score among correct leave-one-out calls) and (best - second >= 20 bits); otherwise 'unassigned'. The cutoffs come from MCO_OUT/loo_scores.tsv."""
import sys, subprocess, collections, pandas as pd
out, fa, groups, dst = sys.argv[1:5]
loo = pd.read_csv(f"{out}/loo_scores.tsv", sep="\t"); fams = sorted(loo.family.unique())
cut = {f: loo[(loo.family == f) & (loo.call == f)]["s_" + f].min() for f in fams}
sc = {}
for f in fams:
    p = subprocess.run(["hmmsearch", "--noali", "--cpu", "4", "-Z", "1000", "--tblout", "/dev/stdout", "-o", "/dev/null", f"{out}/{f}.hmm", fa], check=True, capture_output=True, text=True)
    for l in p.stdout.splitlines():
        if not l.startswith("#"): x = l.split(); sc.setdefault(x[0], {})[f] = float(x[5])
G = pd.read_csv(groups, sep="\t", index_col=0).group.to_dict()
rows = []
for q, g in G.items():
    s = {f: sc.get(q, {}).get(f, 0.0) for f in fams}; best = max(s, key=s.get); v = sorted(s.values()); margin = v[-1] - v[-2]
    ok = s[best] >= cut[best] and margin >= 20
    rows.append(dict(id=q, group=g, best_family=best, call=best if ok else "unassigned", best_score=s[best], margin=margin, **{"s_" + f: s[f] for f in fams}))
d = pd.DataFrame(rows); d.to_csv(dst, sep="\t", index=False, float_format="%.1f")
print("cutoffs:", {f: round(c, 1) for f, c in cut.items()})
print(pd.crosstab(d.group, d.call).to_string())
