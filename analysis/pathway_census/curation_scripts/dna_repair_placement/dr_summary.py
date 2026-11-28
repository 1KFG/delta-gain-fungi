#!/usr/bin/python3.12
"""Aggregate the per-tree results of the DNA repair joint trees into one table (PROVISIONAL). Run from analysis/pathway_census.
Output: results/step5/dna_repair/{os.environ.get("DR_SUFFIX","")}step_calls.PROVISIONAL.tsv (one row per step) and {os.environ.get("DR_SUFFIX","")}tree_sizes.PROVISIONAL.tsv (one row per tree).
Label rule (PROPOSED): `target` when the step has a target in the best tree, the target holds at most 90% of the tree leaves, and the target
exists in at least 80% of the NNI bootstrap trees; otherwise `family present`. A target with fewer than half of its proteins exclusive to the step (label D) is `family present`. A target whose median Jaccard (replicate target against best-tree target) is below 0.5 is flagged in the label. A tree without bootstrap gets `unknown stability`."""
import csv, json, os, sys
R = "results/step5/" + os.environ.get("DR_RESDIR", "dna_repair")
trees = list(csv.DictReader(open(os.environ.get("DR_TREES", "curation_scripts/dna_repair_placement/trees.tsv")), delimiter="\t"))
hits = {r["step"]: r for r in csv.DictReader(open("results/search/dna_repair_merged_v2/search_hits_per_step.PROVISIONAL.tsv"), delimiter="\t")}
excl = {(r["tree"], r["step"]): r for r in csv.DictReader(open(f"{R}/{os.environ.get("DR_SUFFIX","")}step_exclusive.PROVISIONAL.tsv"), delimiter="\t")}
# DR_BS_MAP="tree=folder,..." sets another bootstrap folder for a tree (default bootstrap_nni). DR_OUT_SUFFIX sets the output prefix (default DR_SUFFIX).
BSMAP = dict(kv.split("=") for kv in os.environ.get("DR_BS_MAP", "").split(",") if kv)
OUTSUF = os.environ.get("DR_OUT_SUFFIX", os.environ.get("DR_SUFFIX", ""))
steprows, treerows = [], []
for t in trees:
    T = t["tree"]; d = f"{R}/{T}"
    if not os.path.exists(f"{d}/joint_report/calls_per_step.tsv"): continue
    cr = json.load(open(f"{d}/clade_report.json")); bsd = BSMAP.get(T, "bootstrap_nni")
    stab = json.load(open(f"{d}/{bsd}/stability.json"))["steps"] if os.path.exists(f"{d}/{bsd}/stability.json") else {}
    sup = {r["node"]: r for r in csv.DictReader(open(f"{d}/{bsd}/support_nodes.tsv"), delimiter="\t")} if os.path.exists(f"{d}/{bsd}/support_nodes.tsv") else {}
    nb = json.load(open(f"{d}/{bsd}/stability.json"))["n_bootstrap_trees"] if stab else 0
    for r in csv.DictReader(open(f"{d}/joint_report/calls_per_step.tsv"), delimiter="\t"):
        s = r["step"]; ps = cr["per_step"][s]; n = cr["n_leaves"]
        ts = ps.get("target_size")
        st = stab.get(s)
        if ts is None: label = "family present (no target)"
        elif ts > 0.9 * n: label = "family present (target > 90% of leaves)"
        elif (T, s) in excl and int(excl[(T, s)]["in_target"]) > 0 and int(excl[(T, s)]["in_target_only_of_this_step"]) < 0.5 * int(excl[(T, s)]["in_target"]): label = "family present (D: target overlaps the target of a sibling step)"
        elif not st: label = "unknown stability"
        elif st["fraction_with_target"] < 0.8: label = "family present (unstable target)"
        elif st["median_jaccard_with_best_target"] is not None and st["median_jaccard_with_best_target"] < 0.5: label = "target (leaf set unstable: median Jaccard < 0.5)"
        else: label = "target"
        flag = bool(st and st["median_jaccard_with_best_target"] is not None and st["median_jaccard_with_best_target"] < 0.5)
        reason = label
        label = "target" if label.startswith("target") else ("family present" if label.startswith("family present") else label)
        steprows.append([T, s, r["proteins_with_hit"], r["target"], r["other_side"], r["unassigned"], r["not_extracted"], r["genomes_with_hit"],
                         r["genomes_with_assigned"], n, ts if ts is not None else "", ps.get("target_references", ""), ps.get("target_representatives", ""),
                         (excl.get((T, s)) or {}).get("in_target_only_of_this_step", ""), f'{st["trees_with_target"]}/{nb}' if st else "", (sup.get("target."+s) or {}).get("tbe", ""), f'{st["median_jaccard_with_best_target"]:.2f}' if st and st["median_jaccard_with_best_target"] is not None else "", label, flag, reason])
    treerows.append([T, ",".join(x for x in t["steps"].split(",")), cr["n_leaves"], cr["n_references"], cr["n_representatives_in_tree"]])
with open(f"{R}/{OUTSUF}step_calls.PROVISIONAL.tsv", "w") as fo:
    fo.write("\t".join(["tree", "step", "proteins_with_hit", "target", "other_side", "unassigned", "not_extracted", "genomes_with_hit", "genomes_with_target_protein",
                        "tree_leaves", "target_leaves", "target_refs", "target_reps", "in_target_only_of_this_step", "bootstrap_trees_with_target", "target_edge_tbe", "median_jaccard", "label", "flag_unstable_leaf_set", "reason"]) + "\n")
    for r in steprows: fo.write("\t".join(map(str, r)) + "\n")
with open(f"{R}/{OUTSUF}tree_sizes.PROVISIONAL.tsv", "w") as fo:
    fo.write("tree\tsteps\tleaves\treferences\trepresentatives\n")
    for r in treerows: fo.write("\t".join(map(str, r)) + "\n")
print(len(steprows), "steps in", len(treerows), "trees")
