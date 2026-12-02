#!/usr/bin/python3.12
"""Before (seqdb extraction) / after (protein file of the search) table for the 18 DNA repair trees (PROVISIONAL). Run from analysis/pathway_census.
Output: results/step5/dna_repair_v2/before_after.PROVISIONAL.tsv"""
import csv
R = "results/step5"
old = {(r["tree"], r["step"]): r for r in csv.DictReader(open(f"{R}/dna_repair/step_calls.seqdb_extraction.PROVISIONAL.tsv"), delimiter="\t")}
new = {(r["tree"], r["step"]): r for r in csv.DictReader(open(f"{R}/dna_repair_v2/step_calls.PROVISIONAL.tsv"), delimiter="\t")}
oe = {(r["tree"], r["step"]): r for r in csv.DictReader(open(f"{R}/dna_repair/step_exclusive.seqdb_extraction.PROVISIONAL.tsv"), delimiter="\t")}
ne = {(r["tree"], r["step"]): r for r in csv.DictReader(open(f"{R}/dna_repair_v2/step_exclusive.PROVISIONAL.tsv"), delimiter="\t")}
def num(x):
    try: return int(x)
    except Exception: return None
cols = ["tree", "step", "rows", "rows_in_target_old", "rows_in_target_new", "exclusive_old", "exclusive_new", "not_extracted_old", "not_extracted_new",
        "genomes_with_target_protein_old", "genomes_with_target_protein_new", "label_old", "label_new", "flag_old", "flag_new", "label_changed", "in_target_share_old", "in_target_share_new"]
with open(f"{R}/dna_repair_v2/before_after.PROVISIONAL.tsv", "w") as fo:
    fo.write("\t".join(cols) + "\n")
    for k in old:
        o, n = old[k], new.get(k)
        if n is None: continue
        rows = int(n["proteins_with_hit"])
        ot, nt = num(o["target"]), num(n["target"])
        sh = lambda t: f"{100*t/rows:.1f}%" if t is not None else ""
        fo.write("\t".join(map(str, [k[0], k[1], rows, o["target"], n["target"], (oe.get(k) or {}).get("in_target_only_of_this_step", ""), (ne.get(k) or {}).get("in_target_only_of_this_step", ""),
                 o["not_extracted"], n["not_extracted"], o["genomes_with_target_protein"], n["genomes_with_target_protein"], o["label"], n["label"], o["flag_unstable_leaf_set"], n["flag_unstable_leaf_set"],
                 "CHANGED" if (o["label"] != n["label"]) else "", sh(ot), sh(nt)])) + "\n")
print(open(f"{R}/dna_repair_v2/before_after.PROVISIONAL.tsv").read())
