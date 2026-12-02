#!/usr/bin/env python3.12
"""Collate compare.json of all trees into TSV tables and a markdown print. usage: collate.py <pigment_replace dir> <trees.tsv> <out dir>"""
import csv, json, sys
from pathlib import Path
base, trees, out = Path(sys.argv[1]), sys.argv[2], Path(sys.argv[3]); out.mkdir(parents=True, exist_ok=True)
T = list(csv.DictReader(open(trees), delimiter="\t"))
import subprocess, io
GT = "/bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi_wt_melanin/analysis/pathway_census/results/manifests/genomes.tsv.zst"
SP = {r["locustag"]: (r["species"], r["phylum"]) for r in csv.DictReader(io.StringIO(subprocess.run(["zstd", "-dc", GT], capture_output=True, text=True, check=True).stdout), delimiter="\t")}
def J(t):
    p = base / t["tree"] / "compare.json"
    return json.load(open(p)) if p.exists() else None
def lab(d):
    return ";".join(f"{k}={v}" for k, v in sorted(d.items()))
with open(out / "before_after.tsv", "w") as fb, open(out / "extraction.tsv", "w") as fe, open(out / "leaf_check.tsv", "w") as fl, open(out / "genome_changes.tsv", "w") as fg:
    fb.write("tree\tstep\trows\tbefore_placed\tbefore_target\tbefore_genomes\tbefore_labels\tctrl_placed\tctrl_target\tctrl_genomes\tafter_placed\tafter_target\tafter_genomes\tafter_labels\tassign_steps_after_assigned\tassign_steps_after_genomes\tgenomes_lost\tgenomes_gained\tclade_changed_same_protein\tclade_changed_due_to_epa_only\tclade_changed_due_to_extraction\n")
    fe.write("tree\trows\told_extracted\told_failures\told_causes\tnew_extracted\tnew_failures\tnew_causes\tgenomes_seqdb_fallback\trows_seqdb_fallback\tdomains_different_sequence\tdomains_only_new\tdomains_only_old\n")
    fl.write("tree\tleaves\tbfd_id_leaves\tbfd_leaves_in_domains\tbfd_leaves_not_in_domains\tleaves_differ\tdiffer_new_seq_other_clade\tdiffer_by_role\tleaf_clade_to_new_seq_clade\n")
    fg.write("tree\tstep\tchange\tgenome\tspecies\tphylum\tdue_to\n")
    for t in T:
        r = J(t)
        if not r: continue
        b, c, a = r["before"], r.get("ctrl") or {}, r["after"]
        fb.write("\t".join(map(str, [t["tree"], t["step"], r["rows"], b["placed"], b["target"], b["genomes_target"], lab(b["labels"]), c.get("placed", ""), c.get("target", ""), c.get("genomes_target", ""),
            a["placed"], a["target"], a["genomes_target"], lab(a["labels"]), a.get("assign_steps_labels", {}).get("assigned", ""), a.get("assign_steps_genomes_assigned", ""),
            len(r["genomes_lost_before_to_after"]), len(r["genomes_gained_before_to_after"]), r["clade_changed_before_after_same_protein"], r.get("clade_changed_before_ctrl_same_protein", ""), r.get("clade_changed_ctrl_after_same_protein", "")])) + "\n")
        eo, en = r["extract_old"], r["extract_new"]
        fe.write("\t".join(map(str, [t["tree"], r["rows"], eo["domains_extracted"], eo["failures"], lab(eo["failures_by_cause"]), en["domains_extracted"], en["failures"], lab(en["failures_by_cause"]),
            en.get("genomes_seqdb_fallback", ""), en.get("rows_seqdb_fallback", ""), r["domains_different_sequence"], r["domains_only_new"], r["domains_only_old"]])) + "\n")
        fl.write("\t".join(map(str, [t["tree"], r["leaves_total"], r["leaves_bfd_ids"], r["leaves_bfd_in_new_domains"], r["leaves_bfd_not_in_new_domains"], r["leaves_differ_from_search_file"],
            r["leaves_differ_new_seq_in_other_clade"], lab(r["leaves_differ_by_role"]), lab(r["leaves_differ_clade_transitions"])])) + "\n")
        epa = set(r.get("genomes_gained_before_to_ctrl", []))
        for g in r["genomes_lost_before_to_after"]: fg.write(f"{t['tree']}\t{t['step']}\tlost\t{g}\t{SP.get(g, ('?', '?'))[0]}\t{SP.get(g, ('?', '?'))[1]}\t\n")
        for g in r["genomes_gained_before_to_after"]:
            fg.write(f"{t['tree']}\t{t['step']}\tgained\t{g}\t{SP.get(g, ('?', '?'))[0]}\t{SP.get(g, ('?', '?'))[1]}\t{'epa_settings' if g in epa else 'extraction'}\n")
for f in ("before_after", "extraction", "leaf_check"):
    print(f"## {f}"); print(open(out / f"{f}.tsv").read())
