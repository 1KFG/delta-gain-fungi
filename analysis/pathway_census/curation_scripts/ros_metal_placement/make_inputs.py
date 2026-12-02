#!/usr/bin/env python3.12
"""Build the tree inputs of one JOINT tree for the ROS and metal placement run (2026-11-27, PROVISIONAL).

Record of the method, a one-off build helper, not general tested code. Run from analysis/pathway_census with module hmmer/3.4.
It uses the step 5 tools of the melanin branch: curation_scripts/melanin_myco_step5/fetch_family.py, bin/screen_outgroups.py,
bin/select_family_leaves.py, bin/cut_leaves_to_domain.py. Network: rest.uniprot.org (family fetch).

Steps (rules PROPOSED):
  1. References of every step go in the tree as they are in refs/ (not cut; the NRPS references are already the cut A domain).
  2. Decoys: the decoy files of the steps, minus every accession that is a reference of a step of this tree (it is a leaf
     already). A decoy stays when it passes the alignability screen (best domain >= 10 bits and covering >= 0.5 of
     the HMM) on at least one HMM of the tree. It is cut to the domain of the HMM where it scores highest among those it passes.
  3. Named leaves and outgroups: reviewed UniProt entries of the Pfam families (fetch_family.py), screened on the HMM of
     every step of the tree. Eligible: passes the screen on the PRIMARY HMM, scores below the floor of EVERY step HMM (a protein
     at or above a floor would be a candidate). No EC or gene-name exclusion. select_family_leaves.py takes named leaves
     (fungal, one per organism) and outgroups (non-fungal first, evenly spaced score ranks; fungal outgroups are then dropped by this script); then the leaves are cut to the
     primary domain.
Output folder: refs_all.faa, refs_<step>.faa, decoys_all.faa, decoys_<step>.faa, named_members.faa, outgroups.faa,
  screen_*.tsv, leaves/ provenance, tables.
"""
import argparse
import csv
import subprocess
import sys
from pathlib import Path

PY = "/usr/bin/python3.12"


def read_fasta(path):
    name, hdr, seq = None, None, []
    for line in open(path):
        line = line.rstrip("\n")
        if line.startswith(">"):
            if name is not None:
                yield name, hdr, "".join(seq)
            hdr = line[1:]
            name, seq = hdr.split()[0], []
        elif line.strip():
            seq.append(line.strip())
    if name is not None:
        yield name, hdr, "".join(seq)


def write_fasta(path, recs):
    with open(path, "w") as fo:
        for name, hdr, seq in recs:
            fo.write(f">{hdr}\n")
            for i in range(0, len(seq), 80):
                fo.write(seq[i:i + 80] + "\n")


def accession_of(token):
    parts = token.split("|")
    return parts[1] if len(parts) >= 3 else token


def run(cmd):
    print("+", " ".join(str(c) for c in cmd), flush=True)
    subprocess.run([str(c) for c in cmd], check=True)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", required=True)
    ap.add_argument("--steps", nargs="+", required=True, help="pathway/step ...; the first is the primary step")
    ap.add_argument("--pfams", nargs="+", required=True)
    ap.add_argument("--hmm-dir", default="results/step3/ros_metal/hmms_all")
    ap.add_argument("--min-scores", default="results/step3/ros_metal/min_scores.ros_metal.PROVISIONAL.tsv")
    ap.add_argument("--max-other", type=int, default=400)
    ap.add_argument("--n-named", type=int, default=10)
    ap.add_argument("--n-outgroup", type=int, default=6)
    ap.add_argument("--no-fetch", action="store_true", help="reuse family/ already in --out")
    a = ap.parse_args()
    out = Path(a.out)
    (out / "family").mkdir(parents=True, exist_ok=True)
    (out / "leaves").mkdir(exist_ok=True)
    steps = [s.split("/") for s in a.steps]  # (pathway, step)
    names = [s for _, s in steps]
    primary = names[0]
    hmm = {s: f"{a.hmm_dir}/{s}.PROVISIONAL.hmm" for s in names}
    floors = {}
    for row in csv.reader(open(a.min_scores), delimiter="\t"):
        if row and row[0] in names:
            floors[row[0]] = float(row[1])
    assert set(floors) == set(names), f"floors missing: {set(names) - set(floors)}"
    print("floors", floors)

    # 1. references
    refs_all, ref_ids = [], set()
    for pw, s in steps:
        recs = list(read_fasta(f"refs/{pw}/{s}.faa"))
        write_fasta(out / f"refs_{s}.faa", recs)
        for r in recs:
            if r[0] in ref_ids:
                raise SystemExit(f"reference {r[0]} listed by two steps")
            ref_ids.add(r[0])
        refs_all += recs
    write_fasta(out / "refs_all.faa", refs_all)

    # 2. decoys: not a reference; alignable (best domain >= 10 bits, coverage >= 0.5) on at least one HMM of the tree;
    #    cut to the domain of the HMM with the highest score among those it passes
    listed_dec, dec_by_step, dec_seq = set(), {}, {}
    for pw, s in steps:
        p = Path(f"refs/{pw}/decoys/{s}.faa")
        recs = [r for r in read_fasta(p)] if p.exists() else []
        listed_dec |= {r[0] for r in recs}
        dec_by_step[s] = [r[0] for r in recs if r[0] not in ref_ids]
        for r in recs:
            if r[0] not in ref_ids:
                dec_seq[r[0]] = r
    write_fasta(out / "decoys_raw.faa", list(dec_seq.values()))
    cut_recs, rows = {}, []
    if dec_seq:
        run([PY, "bin/screen_outgroups.py", "--fasta", out / "decoys_raw.faa", "--hmm", *[hmm[s] for s in names],
             "--out", out / "screen_decoys.tsv"])
        sc = {}
        for row in csv.DictReader(open(out / "screen_decoys.tsv"), delimiter="\t"):
            if row["pass_best"] == "True":
                sc.setdefault(accession_of(row["protein"]), []).append((float(row["best_score"]), row["hmm"]))
        for acc, r in dec_seq.items():
            if acc not in sc:
                rows.append((acc, "", "fails the screen on every HMM"))
                continue
            sc_best, h = max(sc[acc])
            tmp = out / f"_dec_{acc}.faa"
            write_fasta(tmp, [r])
            run([PY, "bin/cut_leaves_to_domain.py", "--fasta", tmp, "--hmm", hmm[h], "--out-fasta", out / f"_dec_{acc}.cut.faa",
                 "--out-table", out / f"_dec_{acc}.tsv"])
            cut_recs[acc] = list(read_fasta(out / f"_dec_{acc}.cut.faa"))[0]
            rows.append((acc, h, f"kept; best score {sc_best}"))
            for f in (tmp, out / f"_dec_{acc}.cut.faa", out / f"_dec_{acc}.tsv"):
                f.unlink()
    (out / "decoys_decision.tsv").write_text("decoy\tcut_with_hmm\tresult\n" + "".join("\t".join(x) + "\n" for x in rows))
    write_fasta(out / "decoys_all.faa", list(cut_recs.values()))
    for s in names:
        write_fasta(out / f"decoys_{s}.faa", [cut_recs[a_] for a_ in dec_by_step[s] if a_ in cut_recs])
        print(f"decoys {s}: listed {len(dec_by_step[s])} non-reference, kept {sum(1 for a_ in dec_by_step[s] if a_ in cut_recs)}")
    print(f"decoys kept in the tree: {len(cut_recs)} of {len(dec_seq)}")

    # 3. family leaves
    if not a.no_fetch:
        run([PY, "curation_scripts/melanin_myco_step5/fetch_family.py", "--out", out / "family", "--max-other",
             a.max_other, *a.pfams])
    fam = []
    for pf in a.pfams:
        for kind in ("fungal", "other"):
            fam += list(read_fasta(out / "family" / f"{pf}.{kind}.faa"))
    # one header per accession (a protein can carry two of the Pfam ids)
    uniq, seen = [], set()
    for r in fam:
        if accession_of(r[0]) not in seen:
            seen.add(accession_of(r[0]))
            uniq.append(r)
    write_fasta(out / "family.faa", uniq)
    print(f"family proteins: {len(fam)} fetched, {len(uniq)} distinct accessions")
    run([PY, "bin/screen_outgroups.py", "--fasta", out / "family.faa", "--hmm", *[hmm[s] for s in names],
         "--out", out / "screen_family.tsv"])
    meta = [str(out / "family" / f"{pf}.{k}.tsv") for pf in a.pfams for k in ("fungal", "other")]
    faa = [str(out / "family" / f"{pf}.{k}.faa") for pf in a.pfams for k in ("fungal", "other")]
    excl = ",".join(sorted(ref_ids | listed_dec))
    run([PY, "bin/select_family_leaves.py", "--screen", out / "screen_family.tsv", "--meta", *meta, "--fasta", *faa,
         "--hmm", primary, "--mode", "best", "--max-score", floors[primary], "--exclude-ids", excl,
         "--n-named", a.n_named, "--n-outgroup", a.n_outgroup, "--out-named", out / "leaves" / "named.faa",
         "--out-outgroups", out / "leaves" / "outgroups.faa", "--out-provenance", out / "leaves" / "provenance.tsv",
         "--out-exclusions", out / "leaves" / "exclusions.tsv"])
    # floors of the other steps: drop a leaf that scores at or above one
    best = {}
    for row in csv.DictReader(open(out / "screen_family.tsv"), delimiter="\t"):
        if row["best_score"]:
            best[(row["hmm"], accession_of(row["protein"]))] = float(row["best_score"])
    dropped = []
    fungal = {r["accession"]: r["fungal"] for r in csv.DictReader(open(out / "leaves" / "provenance.tsv"), delimiter="\t")}
    for kind in ("named", "outgroups"):
        recs = list(read_fasta(out / "leaves" / f"{kind}.faa"))
        keep = []
        for r in recs:
            bad = [s for s in names if best.get((s, accession_of(r[0])), -1) >= floors[s]]
            if kind == "outgroups" and fungal.get(accession_of(r[0]), "").lower() in ("true", "yes", "1"):
                bad = bad + ["fungal_outgroup_not_used"]
            if bad:
                dropped.append((kind, r[0], ",".join(bad)))
            else:
                keep.append(r)
        write_fasta(out / "leaves" / f"{kind}.floorok.faa", keep)
    (out / "leaves" / "dropped_by_other_floors.tsv").write_text(
        "kind\taccession\tstep_floor_reached\n" + "".join("\t".join(d) + "\n" for d in dropped))
    for kind, fn in (("named", "named_members.faa"), ("outgroups", "outgroups.faa")):
        src = out / "leaves" / f"{kind}.floorok.faa"
        if list(read_fasta(src)):
            run([PY, "bin/cut_leaves_to_domain.py", "--fasta", src, "--hmm", hmm[primary], "--out-fasta", out / fn,
                 "--out-table", out / f"{kind}_cut.tsv"])
        else:
            (out / fn).write_text("")
    print("named", len(list(read_fasta(out / "named_members.faa"))), "outgroups", len(list(read_fasta(out / "outgroups.faa"))),
          "dropped by other floors", len(dropped))


def seen_ids(recs):
    return {r[0] for r in recs}


if __name__ == "__main__":
    main()
