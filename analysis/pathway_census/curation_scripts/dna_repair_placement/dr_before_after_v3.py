#!/usr/bin/python3.12
"""Old trees (dna_repair_v2: fixed extraction on the first trees) against rebuilt trees (dna_repair_v3) for the 18 DNA repair trees (PROVISIONAL).
Run from analysis/pathway_census. Output: results/step5/dna_repair_v3/before_after_rebuild.PROVISIONAL.tsv"""
import csv
R = "results/step5"
def load(p): return {(r["tree"], r["step"]): r for r in csv.DictReader(open(p), delimiter="\t")}
old = load(f"{R}/dna_repair_v2/step_calls.PROVISIONAL.tsv"); new = load(f"{R}/dna_repair_v3/step_calls.PROVISIONAL.tsv")
cols = ["tree", "step", "rows", "in_target_old", "in_target_new", "genomes_target_old", "genomes_target_new", "target_leaves_old", "target_leaves_new", "tree_leaves_old", "tree_leaves_new",
        "exclusive_old", "exclusive_new", "boot_target_old", "boot_target_new", "tbe_old", "tbe_new", "jaccard_old", "jaccard_new", "label_old", "label_new", "flag_old", "flag_new", "label_changed", "reason_new"]
with open(f"{R}/dna_repair_v3/before_after_rebuild.PROVISIONAL.tsv", "w") as fo:
    fo.write("\t".join(cols) + "\n")
    for k, o in old.items():
        n = new.get(k)
        if not n: continue
        fo.write("\t".join(map(str, [k[0], k[1], n["proteins_with_hit"], o["target"], n["target"], o["genomes_with_target_protein"], n["genomes_with_target_protein"], o["target_leaves"], n["target_leaves"],
                 o["tree_leaves"], n["tree_leaves"], o["in_target_only_of_this_step"], n["in_target_only_of_this_step"], o["bootstrap_trees_with_target"], n["bootstrap_trees_with_target"],
                 o["target_edge_tbe"], n["target_edge_tbe"], o["median_jaccard"], n["median_jaccard"], o["label"], n["label"], o["flag_unstable_leaf_set"], n["flag_unstable_leaf_set"],
                 "CHANGED" if o["label"] != n["label"] or o["flag_unstable_leaf_set"] != n["flag_unstable_leaf_set"] else "", n["reason"]])) + "\n")
print(open(f"{R}/dna_repair_v3/before_after_rebuild.PROVISIONAL.tsv").read())
