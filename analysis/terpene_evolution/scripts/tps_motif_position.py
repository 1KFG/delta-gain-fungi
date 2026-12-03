#!/usr/bin/env python3
"""Where does the DDxxD motif sit in each class I/II candidate protein?

Uses the A2M alignments written by tps_hmm_column_check.py (refs/hmm_work/<family>.a2m).
For each candidate and each family:
  - node_start: HMM node of the motif's first residue (from the profile consensus)
  - res_start:  1-based residue index in the unaligned protein for the motif's first residue
  - protein length, and the Pfam domain start/end from the BFD pfam table
Output: results/tps_motif_position.tsv
"""
import csv
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import tps_hmm_column_check as hc  # noqa: E402

ROOT = hc.ROOT
WORK = hc.WORK
OUT = os.path.join(ROOT, "results", "tps_motif_position.tsv")
PFAM_TSV = os.path.join(ROOT, "results", "tps_candidate_pfam_domains.tsv")


def residue_index_map(a2m_path):
    """{name: {node: residue_index}} for match-state residues (upper or '-' columns).
    Residue index counts real residues only (upper or lower case), skipping '-' and '.'."""
    out, name, buf = {}, None, []

    def flush():
        if name is None:
            return
        seq = "".join(buf)
        mapping, node, res = {}, 0, 0
        for c in seq:
            if c == "-" or c == ".":
                if c == "-":
                    node += 1
                continue
            if c.isupper():
                node += 1
                res += 1
                mapping[node] = res
            else:  # insert residue (lowercase): counts toward protein position only
                res += 1
        out[name] = mapping

    with open(a2m_path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith(">"):
                flush()
                name, buf = line[1:].split()[0], []
            elif line:
                buf.append(line)
    flush()
    return out


def main():
    cands = [r for r in csv.DictReader(open(hc.CANDS), delimiter="\t")
             if r["class_screen"] in ("class_I_candidate", "class_II_candidate")]
    lengths = {r["gene_id"]: r["aa_len"] for r in cands}
    classes = {r["gene_id"]: r["class_screen"] for r in cands}

    dom = {}
    for r in csv.DictReader(open(PFAM_TSV), delimiter="\t"):
        dom.setdefault((r["gene_id"], r["pfam_id"]), []).append((int(r["ali_from"]), int(r["ali_to"])))

    rows = []
    for fam in hc.FAMILIES:
        a2m = os.path.join(WORK, fam + ".a2m")
        cons = hc.consensus(os.path.join(WORK, fam + ".hmm"))
        nodes = hc.motif_nodes(cons)["DDxxD"]
        idx = residue_index_map(a2m)
        for gid in classes:
            if gid not in idx:
                continue
            m = idx[gid]
            for s in nodes:
                first = m.get(s)
                last = m.get(s + 4)
                d = dom.get((gid, fam), [])
                dstart = min((a for a, _ in d), default="")
                dend = max((b for _, b in d), default="")
                rows.append({
                    "gene_id": gid, "class_screen": classes[gid], "family": fam,
                    "aa_len": lengths[gid], "node_start": s,
                    "motif_res_start": first, "motif_res_end": last,
                    "rel_pos_in_protein": round(first / int(lengths[gid]), 3) if first else "",
                    "domain_ali_start": dstart, "domain_ali_end": dend,
                    "motif_offset_from_domain_start": (first - dstart) if (first and dstart != "") else "",
                })
    with open(OUT, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    print(f"wrote {len(rows)} rows to {OUT}")


if __name__ == "__main__":
    main()
