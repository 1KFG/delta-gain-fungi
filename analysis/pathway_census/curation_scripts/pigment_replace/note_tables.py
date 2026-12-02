#!/usr/bin/env python3.12
"""Print markdown tables for the note from the collated TSVs. usage: note_tables.py <tables dir>"""
import csv, sys
from pathlib import Path
d = Path(sys.argv[1])
def rows(f): return list(csv.DictReader(open(d / f), delimiter="\t"))
def n(x): return f"{int(x):,}" if str(x).lstrip("-").isdigit() else x
print("### Before and after per step\n")
print("| Tree | Step | Rows | Placed (b / ctrl / a) | In target (b / ctrl / a) | Genomes with a protein in target (b / ctrl / a) | Labels before | Labels after |\n|---|---|---|---|---|---|---|---|")
for r in rows("before_after.tsv"):
    print(f"| {r['tree']} | {r['step']} | {n(r['rows'])} | {n(r['before_placed'])} / {n(r['ctrl_placed'])} / {n(r['after_placed'])} | {n(r['before_target'])} / {n(r['ctrl_target'])} / {n(r['after_target'])} | {n(r['before_genomes'])} / {n(r['ctrl_genomes'])} / {n(r['after_genomes'])} | {r['before_labels']} | {r['after_labels']} |")
print("\n### Extraction\n")
print("| Tree | Rows | Extracted old | Failures old (cause) | Extracted new | Failures new | Genomes / rows read from seqdb (file newer than search) | Domains with a different sequence | Domains only in new |\n|---|---|---|---|---|---|---|---|---|")
for r in rows("extraction.tsv"):
    print(f"| {r['tree']} | {n(r['rows'])} | {n(r['old_extracted'])} | {r['old_failures']} ({r['old_causes']}) | {n(r['new_extracted'])} | {r['new_failures']} | {r['genomes_seqdb_fallback']} / {r['rows_seqdb_fallback']} | {r['domains_different_sequence']} | {r['domains_only_new']} |")
print("\n### Leaf sequence check\n")
print("| Tree | BFD-id leaves of all leaves | Leaves that differ from the search file | New sequence places in another clade than its leaf | Leaf clade to new-sequence clade |\n|---|---|---|---|---|")
for r in rows("leaf_check.tsv"):
    print(f"| {r['tree']} | {r['bfd_id_leaves']} of {r['leaves']} | {r['leaves_differ']} | {r['differ_new_seq_other_clade']} | {r['leaf_clade_to_new_seq_clade']} |")
