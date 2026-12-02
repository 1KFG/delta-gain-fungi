#!/usr/bin/env python3.12
"""Before/after of the pigment-tree re-placement (2026-11-27). PROVISIONAL.
usage: compare.py <pigment_replace dir> <tree> <alias tsv>
Reads <tree>/old (original run), <tree>_ctrl (old domains, new epa-ng settings), <tree> (fixed extraction, new epa-ng settings).
Writes <tree>/compare.json and <tree>/genome_call_changes.tsv. Definitions (same rule for every run):
  rows      candidate rows of the step (rows of candidates_step.tsv of the NEW run)
  placed    rows with a placement in assign.tsv (our_clade; labels are the our_clade values)
  target    rows with our_clade == target and our_lwr >= 0.5 (the assign_steps rule, min support 0.5)
  genomes   genomes (locustag; alias prefix mapped to its locustag) with >= 1 protein in target"""
import csv, json, re, sys
from pathlib import Path
from collections import Counter
base, tree, alias = Path(sys.argv[1]), sys.argv[2], sys.argv[3]
amap = {r["alias_prefix"]: r["locustag"] for r in csv.DictReader(open(alias), delimiter="\t")}
def genome(pid):
    p = pid.split("_")[0]
    return amap.get(p, p)
def tsv(p):
    return list(csv.DictReader((l for l in open(p) if not l.startswith("#")), delimiter="\t"))
def fa(p):
    d, n, b = {}, None, []
    for l in open(p):
        if l.startswith(">"):
            if n: d[n] = "".join(b)
            n, b = l[1:].split()[0], []
        else: b.append(l.strip())
    if n: d[n] = "".join(b)
    return d
def summ(folder):
    pl = [{"protein_id": r["query"], "clade": r["our_clade"], "support": r["our_lwr"]} for r in tsv(folder / "assign.tsv")]
    lab = Counter(r["clade"] for r in pl)
    tg = [r["protein_id"] for r in pl if r["clade"] == "target" and float(r["support"]) >= 0.5]
    out = {"placed": len(pl), "labels": dict(lab), "target": len(tg), "genomes_target": len({genome(p) for p in tg}), "_genomes": sorted({genome(p) for p in tg}), "_target_ids": tg}
    a = folder / "assigned.PROVISIONAL.tsv"
    if a.exists():
        al = tsv(a)
        c = Counter(r["label"] for r in al)
        out["assign_steps_labels"] = dict(c)
        out["assign_steps_genomes_assigned"] = len({genome(r["protein_id"]) for r in al if r["label"] == "assigned"})
    return out
new, ctrl, old = base / tree, base / f"{tree}_ctrl", base / tree / "old"
res = {"tree": tree}
res["rows"] = len(tsv(new / "candidates_step.tsv"))
res["rows_old_candidates_step"] = len(tsv(old / "candidates_step.tsv"))
S = {"before": summ(old), "ctrl": summ(ctrl) if (ctrl / "assign.tsv").exists() else None, "after": summ(new)}
res.update({k: {kk: vv for kk, vv in v.items() if not kk.startswith("_")} for k, v in S.items() if v})
# genome-level changes
def diff(a, b):
    A, B = set(a["_genomes"]), set(b["_genomes"])
    return sorted(A - B), sorted(B - A)
lost, gained = diff(S["before"], S["after"])
res["genomes_lost_before_to_after"], res["genomes_gained_before_to_after"] = lost, gained
if S["ctrl"]:
    l2, g2 = diff(S["before"], S["ctrl"]); res["genomes_lost_before_to_ctrl"], res["genomes_gained_before_to_ctrl"] = l2, g2
    l3, g3 = diff(S["ctrl"], S["after"]); res["genomes_lost_ctrl_to_after"], res["genomes_gained_ctrl_to_after"] = l3, g3
# per-protein label changes before -> after
def pc(p): return {r["query"]: (r["our_clade"], r["our_lwr"]) for r in tsv(p / "assign.tsv")}
ob, oa = pc(old), pc(new)
oc = pc(ctrl) if S["ctrl"] else {}
res["proteins_in_both"] = len(set(ob) & set(oa))
res["proteins_only_after"] = len(set(oa) - set(ob)); res["proteins_only_before"] = len(set(ob) - set(oa))
res["clade_changed_before_after_same_protein"] = sum(1 for p in set(ob) & set(oa) if ob[p][0] != oa[p][0])
if oc:
    res["clade_changed_before_ctrl_same_protein"] = sum(1 for p in set(ob) & set(oc) if ob[p][0] != oc[p][0])
    res["clade_changed_ctrl_after_same_protein"] = sum(1 for p in set(oc) & set(oa) if oc[p][0] != oa[p][0])
trans = Counter((ob[p][0], oa[p][0]) for p in set(ob) & set(oa) if ob[p][0] != oa[p][0])
res["clade_transitions_before_after"] = {f"{a}->{b}": n for (a, b), n in trans.items()}
with open(new / "genome_call_changes.tsv", "w") as fh:
    fh.write("genome\tchange\n")
    for g in lost: fh.write(f"{g}\tlost_in_target\n")
    for g in gained: fh.write(f"{g}\tgained_in_target\n")
# extraction
fo, fn = json.load(open(old / "extract_summary.json")), json.load(open(new / "extract_summary.json"))
def cause(r):
    return re.split(r"[:]", r["reason"])[0]
res["extract_old"] = {**fo, "failures_by_cause": dict(Counter(cause(r) for r in tsv(old / "extract_failures.tsv")))}
res["extract_new"] = {**fn, "failures_by_cause": dict(Counter(cause(r) for r in tsv(new / "extract_failures.tsv")))}
res["extract_new_failures"] = [(r["protein_id"], r["reason"]) for r in tsv(new / "extract_failures.tsv")]
do, dn = fa(old / "domains.faa"), fa(new / "domains.faa")
res["domains_old"], res["domains_new"] = len(do), len(dn)
res["domains_different_sequence"] = sum(1 for k in dn if k in do and do[k] != dn[k])
res["domains_only_new"] = sum(1 for k in dn if k not in do); res["domains_only_old"] = sum(1 for k in do if k not in dn)
# leaf check: leaves of the tree whose id is a BFD protein id
ref = fa(new / "ref_set.faa")
cm = {r["label"]: r for r in tsv(new / "clade_members.tsv")}
bfd = re.compile(r"^F[0-9A-F]{7}_")
leaves = [k for k in ref if bfd.match(k)]
differ = [k for k in leaves if k in dn and dn[k] != ref[k]]
missing = [k for k in leaves if k not in dn]
res["leaves_total"] = len(ref); res["leaves_bfd_ids"] = len(leaves)
res["leaves_bfd_in_new_domains"] = len(leaves) - len(missing)
res["leaves_bfd_not_in_new_domains"] = len(missing)
res["leaves_differ_from_search_file"] = len(differ)
rows = []
for k in differ:
    c = cm.get(k, {})
    new_pl = oa.get(k, ("not_placed", ""))
    rows.append({"leaf": k, "leaf_role": c.get("role", ""), "leaf_clade": c.get("our_clade", ""), "new_seq_placed_clade": new_pl[0], "support": new_pl[1],
                 "old_len": len(ref[k]), "new_len": len(dn[k]), "n_diff_if_same_len": (sum(1 for x, y in zip(ref[k], dn[k]) if x != y) if len(ref[k]) == len(dn[k]) else "NA"), "same_clade_as_leaf": (c.get("our_clade", "") == new_pl[0])})
res["leaves_differ_new_seq_in_other_clade"] = sum(1 for r in rows if not r["same_clade_as_leaf"])
res["leaves_differ_by_role"] = dict(Counter(r["leaf_role"] for r in rows))
res["leaves_differ_clade_transitions"] = {f"{a}->{b}": n for (a, b), n in Counter((r["leaf_clade"], r["new_seq_placed_clade"]) for r in rows).items()}
with open(new / "leaf_sequence_check.tsv", "w") as fh:
    cols = ["leaf", "leaf_role", "leaf_clade", "new_seq_placed_clade", "support", "old_len", "new_len", "n_diff_if_same_len", "same_clade_as_leaf"]
    fh.write("\t".join(cols) + "\n")
    for r in rows: fh.write("\t".join(str(r[c]) for c in cols) + "\n")
json.dump(res, open(new / "compare.json", "w"), indent=1)
print(json.dumps({k: v for k, v in res.items() if not k.startswith("genomes_") and k != "extract_new_failures"}, indent=1))
for k in ("genomes_lost_before_to_after", "genomes_gained_before_to_after"): print(k, res[k])
